"""Load modal families and propagate amplitudes through width-varying waveguides."""

import json
from pathlib import Path

import numpy as np

__all__ = ["Family", "load_family", "nearest_unitary"]


def nearest_unitary(overlap):
    """Return the polar unitary factor of one matrix or an array of matrices."""
    left, _, right_h = np.linalg.svd(overlap, full_matrices=False)
    return left @ right_h


class Family:
    """A width grid with one tracked modal basis at each sampled cross section."""

    def __init__(self, w_um, neff, te_fraction, ridge_fraction, native_mode, overlap_conj, wavelength_m,
                 *, clamp_negative_imag=True, cladding_index=None):
        """Clamp negative imaginary neff by default to prevent numerical gain near cutoff.

        cladding_index is the highest index outside the waveguide core (the buried oxide for the
        published families). A bound mode must lie above it as well as above the slab modes.
        """
        self.w_um = np.asarray(w_um, dtype=float)
        self.neff = np.asarray(neff, dtype=complex)
        self.te_fraction = np.asarray(te_fraction, dtype=float)
        self.ridge_fraction = np.asarray(ridge_fraction, dtype=float)
        self.native_mode = np.asarray(native_mode)
        self.overlap_conj = np.asarray(overlap_conj, dtype=complex)
        self.wavelength_m = float(wavelength_m)
        self.clamp_negative_imag = bool(clamp_negative_imag)
        self.cladding_index = None if cladding_index is None else float(cladding_index)
        if self.cladding_index is not None and not (np.isfinite(self.cladding_index) and self.cladding_index > 0):
            raise ValueError("Cladding index must be positive and finite")
        if (self.w_um.ndim != 1 or not len(self.w_um) or not np.isfinite(self.w_um).all()
                or np.any(np.diff(self.w_um) <= 0)):
            raise ValueError("Widths must be a finite, nonempty, increasing vector")
        if self.neff.ndim != 2 or self.neff.shape[0] != len(self.w_um) or not self.neff.shape[1]:
            raise ValueError("neff must have shape (widths, modes)")
        for data in (self.te_fraction, self.ridge_fraction, self.native_mode):
            if data.shape != self.neff.shape:
                raise ValueError("Section arrays must have matching shapes")
        n, m = self.neff.shape
        if self.overlap_conj.shape != (n-1, m, m):
            raise ValueError("Expected one overlap matrix per pair of widths")
        if not all(np.isfinite(data).all() for data in (self.neff, self.te_fraction, self.ridge_fraction,
                                                        self.native_mode, self.overlap_conj)):
            raise ValueError("Family contains nonfinite modal data")
        if not np.isfinite(self.wavelength_m) or self.wavelength_m <= 0:
            raise ValueError("Wavelength must be positive and finite")
        propagation_neff = (self.neff.real + 1j * np.maximum(self.neff.imag, 0)
                            if self.clamp_negative_imag else self.neff)
        self._beta = (2*np.pi*1e-6/self.wavelength_m) * propagation_neff
        self._edges = (self.w_um[:-1] + self.w_um[1:]) / 2
        self._unitary = None
        self._half_interface = {}

    @property
    def modes(self):
        """Return the number of modes retained at each section."""
        return self.neff.shape[1]

    def subset(self, low_um, high_um, modes=None):
        """Restrict the width range, optionally retaining the first native modes per section."""
        first, last = self.section_index(low_um), self.section_index(high_um)
        if (first > last or abs(self.w_um[first] - low_um) > 1e-9
                or abs(self.w_um[last] - high_um) > 1e-9):
            raise ValueError("Subset endpoints must be tabulated widths in ascending order")
        sel = slice(first, last+1)
        m = self.modes if modes is None else modes
        if not isinstance(m, (int, np.integer)) or not 1 <= m <= self.modes:
            raise ValueError("Invalid number of retained modes")
        retained = np.sort(np.argsort(self.native_mode[sel], axis=1)[:, :m], axis=1)
        overlap = self.overlap_conj[first:last][np.arange(last-first)[:, None, None],
                                               retained[1:, :, None], retained[:-1, None, :]]
        return Family(self.w_um[sel], *(np.take_along_axis(a[sel], retained, axis=1) for a in
                      (self.neff, self.te_fraction, self.ridge_fraction, self.native_mode)),
                      overlap, self.wavelength_m, clamp_negative_imag=self.clamp_negative_imag,
                      cladding_index=self.cladding_index)

    def section_index(self, width_um):
        """Return the nearest sampled basis; a midpoint tie selects the wider section."""
        if not np.isfinite(width_um) or not self.w_um[0] <= width_um <= self.w_um[-1]:
            raise ValueError(f"Width {width_um} is outside the family")
        return int(np.searchsorted(self._edges, width_um, side="right"))

    def _mode_labels(self, section, *, bound_only):
        real_neff = self.neff[section].real
        te = self.te_fraction[section]
        eligible = te != .5
        if bound_only:
            # Edge: the highest slab-like mode, and never below the cladding. Fully etched strips have
            # no slab, so without the cladding floor a mode in the solver window would set the edge
            # and modes leaking into the buried oxide would count as bound.
            slab = self.ridge_fraction[section] < .05
            floors = [real_neff[slab].max()] if np.any(slab) else []
            if self.cladding_index is not None:
                floors.append(self.cladding_index)
            if floors:
                eligible &= real_neff >= max(floors) + 1e-4

        columns = np.flatnonzero(eligible)
        order = np.lexsort((self.native_mode[section, columns], -real_neff[columns]))
        counts = {"TE": 0, "TM": 0}
        labels = {}
        for column in columns[order]:
            polarization = "TE" if te[column] > .5 else "TM"
            labels[f"{polarization}{counts[polarization]}"] = int(column)
            counts[polarization] += 1
        return labels

    def bound_modes(self, width_um):
        """Map bound TE/TM labels to columns, ranked by descending real neff."""
        return self._mode_labels(self.section_index(width_um), bound_only=True)

    def mode_index(self, width_um, label, *, bound_only=True):
        """Resolve a local TE/TM label, restricting lookup to bound modes by default."""
        section = self.section_index(width_um)
        if not isinstance(label, str) or label[:2] not in ("TE", "TM") or not label[2:].isdigit():
            raise ValueError(f"Invalid mode label {label!r}")
        normalized = f"{label[:2]}{int(label[2:])}"
        labels = self._mode_labels(section, bound_only=bound_only)
        if normalized not in labels:
            bound = labels if bound_only else self.bound_modes(width_um)
            available = ", ".join(bound) or "none"
            raise ValueError(f"Mode {label} unavailable at width {width_um:g} um; bound modes: {available}")
        return labels[normalized]

    def _points(self, points):
        path = np.asarray(points, dtype=float)
        if path.ndim != 2 or path.shape[1] != 2 or not len(path) or not np.isfinite(path).all():
            raise ValueError("Provide finite (x_um, width_um) points")
        if np.any(np.diff(path[:, 0]) <= 0):
            raise ValueError("x_um must be strictly increasing")
        if np.any((path[:, 1] < self.w_um[0]) | (path[:, 1] > self.w_um[-1])):
            raise ValueError("Path widths are outside the family")
        return path

    def _itinerary(self, path):
        for (x0, w0), (x1, w1) in zip(path[:-1], path[1:]):
            if w0 == w1:
                section = self.section_index(w0)
                yield section, x1-x0
                continue
            knots = self._knots(w0, w1, self._edges)
            lengths = (x1-x0) * np.diff(knots) / (w1-w0)
            for a, b, length in zip(knots[:-1], knots[1:], lengths):
                yield self.section_index((a+b) / 2), length

    @staticmethod
    def _knots(w0, w1, boundaries):
        low, high = sorted((w0, w1))
        interior = boundaries[np.searchsorted(boundaries, low, "right"):
                              np.searchsorted(boundaries, high, "left")]
        return np.r_[w0, interior if w1 > w0 else interior[::-1], w1]

    def dwell_lengths(self, points):
        """Return total length in each sampled width bin for a piecewise-linear path, in µm."""
        path = self._points(points)
        lengths = np.zeros(len(self.w_um))
        for section, length in self._itinerary(path):
            lengths[section] += length
        return lengths

    def _interface(self, index):
        if self._unitary is None:
            self._unitary = nearest_unitary(self.overlap_conj)
        return self._unitary[index]

    def _step(self, matrix, current, following):
        if current == following:
            return matrix
        if abs(current-following) != 1:
            raise RuntimeError("Nonadjacent modal bases in a propagation path")
        unitary = self._interface(min(current, following))
        return (unitary if following > current else unitary.conj().T) @ matrix

    def _midpoint_step(self, matrix, a, b, length):
        gap = int(np.searchsorted(self.w_um, min(a, b), side="right") - 1)
        if gap not in self._half_interface:
            eigenvalues, vectors = np.linalg.eig(self._interface(gap))
            half = (vectors * np.exp(.5j * np.angle(eigenvalues))) @ np.linalg.inv(vectors)
            self._half_interface[gap] = nearest_unitary(half)
        half = self._half_interface[gap]
        half_h = half.conj().T
        enter = half if self.section_index(a) == gap else half_h
        exit_basis = half_h if self.section_index(b) == gap else half
        phase = np.exp(.5j * (self._beta[gap] + self._beta[gap+1]) * length)
        return exit_basis @ (phase[:, None] * (enter @ matrix))

    def _midpoint_transmission(self, path):
        matrix = np.eye(self.modes, dtype=complex)
        for (x0, w0), (x1, w1) in zip(path[:-1], path[1:]):
            if w0 == w1:
                section = self.section_index(w0)
                if w0 == self.w_um[section]:
                    matrix *= np.exp(1j * self._beta[section] * (x1-x0))[:, None]
                else:
                    matrix = self._midpoint_step(matrix, w0, w1, x1-x0)
                continue
            knots = self._knots(w0, w1, self.w_um)
            lengths = (x1-x0) * np.diff(knots) / (w1-w0)
            for a, b, length in zip(knots[:-1], knots[1:], lengths):
                matrix = self._midpoint_step(matrix, a, b, length)
        return matrix

    def transmission(self, points, *, method="endpoint"):
        """Return output-by-input complex transmission for piecewise-linear (x_um, width_um).

        Endpoint propagation splits each full gap equally between its sampled bases.
        For a partial gap the phase distance on either side follows its actual length.
        Midpoint staircase propagation uses one constant mean beta per gap, with
        the principal unitary half step mapping into and out of the midpoint basis.
        """
        if method not in ("endpoint", "midpoint"):
            raise ValueError("method must be 'endpoint' or 'midpoint'")
        path = self._points(points)
        if method == "midpoint":
            return self._midpoint_transmission(path)
        current = self.section_index(path[0, 1])
        matrix = np.eye(self.modes, dtype=complex)
        for section, length in self._itinerary(path):
            matrix = self._step(matrix, current, section)
            matrix *= np.exp(1j * self._beta[section] * length)[:, None]
            current = section
        return self._step(matrix, current, self.section_index(path[-1, 1]))

    def transfer_cells(self, lengths_um, *, first, last, lead_um=0., tail_um=0.):
        """Propagate using explicit consecutive gap lengths and optional uniform end leads."""
        lengths = np.asarray(lengths_um, dtype=float)
        if not (0 <= first < len(self.w_um) and 0 <= last < len(self.w_um)):
            raise ValueError("Cell section indices out of range")
        if lengths.shape != (abs(last-first),) or np.any(~np.isfinite(lengths) | (lengths < 0)):
            raise ValueError("Expected one nonnegative finite length per crossed gap")
        if not all(np.isfinite(x) and x >= 0 for x in (lead_um, tail_um)):
            raise ValueError("Lead lengths must be finite and nonnegative")
        matrix = np.diag(np.exp(1j * self._beta[first] * lead_um))
        direction = 1 if last >= first else -1
        for i, length in zip(range(first, last, direction), lengths):
            j = i + direction
            matrix *= np.exp(.5j * self._beta[i] * length)[:, None]
            matrix = self._step(matrix, i, j)
            matrix *= np.exp(.5j * self._beta[j] * length)[:, None]
        return np.exp(1j * self._beta[last] * tail_um)[:, None] * matrix

    def power(self, matrix, input_width_um, input_mode, output_width_um, output_mode, *, bound_only=True):
        """Extract power between labeled ports, using bound modes by default."""
        i = self.mode_index(input_width_um, input_mode, bound_only=bound_only)
        j = self.mode_index(output_width_um, output_mode, bound_only=bound_only)
        return float(abs(matrix[j, i])**2)


def load_family(folder, *, clamp_negative_imag=True):
    """Load a family, suppressing numerical gain from negative imaginary neff by default."""
    folder = Path(folder)
    metadata = json.loads((folder / "family.json").read_text(encoding="utf-8"))
    oxide = metadata.get("oxide_index")
    cladding_index = None if oxide is None else float(np.ravel(oxide)[0])
    with np.load(folder / "sections.npz", allow_pickle=False) as sec, \
            np.load(folder / "overlaps.npz", allow_pickle=False) as overlap:
        return Family(*(sec[key] for key in ("w_um", "neff", "te_fraction", "ridge_fraction", "native_mode")),
                      overlap["overlap_conj"], metadata["wavelength_m"],
                      clamp_negative_imag=clamp_negative_imag, cladding_index=cladding_index)
