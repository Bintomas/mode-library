<div align="center">

# mode-library

**波导模式库 · 求解器外的 EME 拼接**

每套晶圆、每种截面的模式只求一次，存成库；之后改器件的长度和形状，只是一次矩阵连乘。

<p>
  <a href="LICENSE"><img src="docs/img/badge-code.svg" alt="code: MIT"></a>
  <a href="LICENSE-DATA"><img src="docs/img/badge-data.svg" alt="data and docs: CC BY 4.0"></a>
  <a href="families"><img src="docs/img/badge-families.svg" alt="families"></a>
  <a href="families"><img src="docs/img/badge-sections.svg" alt="cross-sections"></a>
  <a href="modelib/__init__.py"><img src="docs/img/badge-deps.svg" alt="dependencies: NumPy only"></a>
</p>

**简体中文** · [English](README.en.md)

[省多少时间](#能省多少时间) · [解决什么问题](#这个项目解决什么问题) · [怎么用](#怎么用) · [数据](#数据) · [方法](#方法) · [验证](#验证到了什么程度) · [适用范围](#适用范围和已知限制) · [补充数据](#怎么补充和纠正数据) · [许可](#版权与许可)

</div>

<div align="center">
<table>
<tr>
<td align="center"><b>约&nbsp;4&nbsp;万倍</b><br><sub>同一根渐变扫&nbsp;19&nbsp;个长度<br>EME&nbsp;4&nbsp;小时&nbsp;45&nbsp;分，本项目&nbsp;0.43&nbsp;s</sub></td>
<td align="center"><b>≤&nbsp;0.002</b><br><sub>斜率不超过&nbsp;0.1&nbsp;的线性渐变<br>与&nbsp;3D&nbsp;FDTD&nbsp;的功率传输之差</sub></td>
<td align="center"><b>15&nbsp;族&nbsp;·&nbsp;8947&nbsp;个截面</b><br><sub>薄膜铌酸锂&nbsp;400、600&nbsp;nm<br>薄膜钽酸锂&nbsp;600&nbsp;nm</sub></td>
<td align="center"><b>只依赖&nbsp;NumPy</b><br><sub>设计器件时<br>不调用求解器</sub></td>
</tr>
</table>
</div>

## 能省多少时间

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/time.zh.dark.svg">
    <img src="docs/img/time.zh.svg" alt="同一个任务的用时：Lumerical EME 4 小时 45 分，本项目 0.43 秒，快约 4 万倍；建这一族的库 4 小时 43 分，只做一次">
  </picture>
</p>

同一个任务，两种做法都实测过。任务取的是 `ln400_rib_1310` 这一族发布前做的那次对照：顶宽 0.80 → 3.00 µm 的线性渐变，扫 19 个长度（20–200 µm），TE0、TM0 两个输入。

| 做法 | 用时 | 条件 |
|---|---|---|
| Lumerical EME | 4&nbsp;小&NoBreak;时&nbsp;45&nbsp;分 | 渐变段分 100 格，每格 20 个模式，求模网格与库相同，单进程 |
| 本项目 | 0.43&nbsp;s | Python 单进程，从启动解释器、载入数据算起；算出的数就是该族 `validation.json` 里的库外值 |
| 本项目，同一根渐变扫 1000 个长度 | 10&nbsp;s | 同上，每个长度约 10 ms |

两种做法相差约 4 万倍。两边结果的差见[验证](#验证到了什么程度)一节。

代价是建库：这一族 783 个截面，最多 32 个进程并行求模，合计 4 小时 43 分，只做一次。也就是说，建一族库的时间和在求解器里算这一根渐变差不多；之后这套晶圆、这种截面上的每一个器件、每一轮扫描，都不用再求模。

EME 和建库在同一台台式机上测，库的用时在另一台台式机上测。EME 用单进程，是因为这种尺寸的截面一个求模任务开多线程不会变快。

## 这个项目解决什么问题

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/problem.zh.dark.svg">
    <img src="docs/img/problem.zh.svg" alt="通常的做法每个器件都重新求模；本项目把求模提前做一次存成库，之后每个器件只做矩阵连乘">
  </picture>
</p>

用本征模展开法（EME）算一个沿传播方向缓慢变化的器件，分三步：

1. 把器件切成很多段，每一段的截面求一次模式；
2. 相邻两段之间算模式的重叠；
3. 把每一段的传播相位和每个交界面的重叠矩阵连乘，得到整个器件的传输。

在我们自己的几个薄膜铌酸锂、薄膜钽酸锂器件的设计流程里，EME 的时间有 75–89&nbsp;% 花在第一步。可是同一套晶圆、同一种截面形状的模式，在不同器件、不同轮次的扫描里被反复求了很多遍。

本项目把第一步提前做完并存下来：

- 对一套固定的晶圆和截面形状，按宽度铺一张网格（以后还会有间隙、弯曲半径等参数），每个格点用有限差分模式求解器（FDE）求一次模式；
- 库里只存两样东西：各模式的有效折射率，相邻格点之间的模式重叠矩阵；
- 设计器件时，一个器件就是网格上的一条路径加上每一步的长度，传输由矩阵连乘得到，不再调用求解器。

改长度、改各段长度的分配、换一条路径，都只是重新连乘一次，用时在毫秒量级，可以直接放进扫描和优化循环。

## 怎么用

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/usage.zh.dark.svg">
    <img src="docs/img/usage.zh.svg" alt="四步：选一族数据，把器件写成路径，连乘得到传输矩阵，按模式名读出功率">
  </picture>
</p>

克隆仓库，在仓库根目录下运行，不需要安装。第三行是自检，约三秒跑完：

```bash
git clone https://github.com/Bintomas/mode-library.git
cd mode-library
python -m unittest discover -s tests
```

下面的例子算一根 40 µm 长、顶宽从 1.00 µm 线性变到 4.00 µm 的渐变，读出 TM0 进、TE1 出的功率比例（结果是 0.0976）：

```python
from modelib import load_family

family = load_family("families/lt600_ridge_1550")
path = [(0.0, 1.00), (40.0, 4.00)]       # (沿程位置, 顶宽)，单位 µm；相邻两点之间线性渐变
matrix = family.transmission(path)        # 传输矩阵，一次连乘
print(family.bound_modes(4.00))           # 该顶宽处的束缚模：名字 → 列号
power = family.power(matrix, 1.00, "TM0", 4.00, "TE1")
```

`bound_modes`、`mode_index` 和 `power` 默认只认束缚模。一个模式的 $`\mathrm{Re}(n_\mathrm{eff})`$ 要比下面两个值都高出至少 $`10^{-4}`$，才算束缚模：

- 平板模上沿：脊区功率比例小于 0.05 的模式中最大的 $`\mathrm{Re}(n_\mathrm{eff})`$；
- SiO₂ 的折射率，取自该族 `family.json` 的 `oxide_index`。全刻蚀的截面两边没有平板，求解窗口里充当上沿的包层模低于 SiO₂；有了这一条，往埋氧层里漏的模式不会算成束缚模。

第一次调用 `transmission` 时，会先把这一族全部交界面的重叠矩阵换成最近酉矩阵，只做这一次（0.2 s 左右）；之后每次调用只做连乘（上面这根 300 级台阶的渐变约 9 ms，125 级台阶约 4 ms；每个截面 32 个模式，我们的台式机上实测）。

调用包只依赖 NumPy。仓库的目录：

| 目录 | 内容 |
|---|---|
| `modelib/` | 调用包：载入一族数据、按路径连乘、按名字取模式 |
| `families/` | 数据，每族一个文件夹 |
| `tests/` | 自检，命令见上 |
| `docs/img/` | 首页用的图：说明图是画的示意图，结果图由 Lumerical MODE 导出 |

## 数据

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/data.zh.dark.svg">
    <img src="docs/img/data.zh.svg" alt="一族数据的五个文件，以及库里存的两样东西：每个截面的模式和相邻截面之间的重叠矩阵">
  </picture>
</p>

每一族是一套晶圆上的一种截面形状，占一个文件夹，里面有：

- `sections.npz`：网格上每个截面的参数（如顶宽）、各模式的有效折射率、偏振成分等标签；
- `overlaps.npz`：相邻截面之间的重叠矩阵；
- `family.json`：完整的截面定义（各层厚度、刻蚀深度、侧壁角、材料模型）、波长、求解器版本，以及从求解器读回的实际设置；
- `README.md`：这一族的说明、已知的数值特性和验证结果；
- `validation.json`：发布前对照的逐点数据。

模式场不入库：脊波导各族一个截面约 200 MB。重新生成所需的全部设置记录在 `family.json`。

已发布的族：

<!-- families:start -->
| 族 | 薄膜 | 截面形状 | 上包层 | 波长 | 截面数&nbsp;×&nbsp;模式数 |
|---|---|---|---|---|---|
| [`ln400_rib_1310`](families/ln400_rib_1310/) | LN&nbsp;400&nbsp;nm | 脊波导 | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_air_1310`](families/ln400_rib_air_1310/) | LN&nbsp;400&nbsp;nm | 脊波导 | 无 | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_1550`](families/ln400_rib_1550/) | LN&nbsp;400&nbsp;nm | 脊波导 | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_air_1550`](families/ln400_rib_air_1550/) | LN&nbsp;400&nbsp;nm | 脊波导 | 无 | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_1310`](families/ln400_strip400_1310/) | LN&nbsp;400&nbsp;nm | 全刻蚀条 | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_air_1310`](families/ln400_strip400_air_1310/) | LN&nbsp;400&nbsp;nm | 全刻蚀条 | 无 | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_1550`](families/ln400_strip400_1550/) | LN&nbsp;400&nbsp;nm | 全刻蚀条 | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_air_1550`](families/ln400_strip400_air_1550/) | LN&nbsp;400&nbsp;nm | 全刻蚀条 | 无 | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip200_1310`](families/ln400_strip200_1310/) | LN&nbsp;400&nbsp;nm | 细条 ¹ | SiO₂ | 1310&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`ln400_strip200_clad1_1310`](families/ln400_strip200_clad1_1310/) | LN&nbsp;400&nbsp;nm | 细条 ¹ | SiO₂（1&nbsp;µm） | 1310&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`ln600_strip300_1550`](families/ln600_strip300_1550/) | LN&nbsp;600&nbsp;nm | 细条 ¹ | SiO₂ | 1550&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`lt600_ridge_1310`](families/lt600_ridge_1310/) | LT&nbsp;600&nbsp;nm | 脊波导 | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_ridge_1550`](families/lt600_ridge_1550/) | LT&nbsp;600&nbsp;nm | 脊波导 | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_zcut_ridge_1550`](families/lt600_zcut_ridge_1550/) | LT&nbsp;600&nbsp;nm（Z&nbsp;切） | 脊波导 | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_zcut_strip280s20_1550`](families/lt600_zcut_strip280s20_1550/) | LT&nbsp;600&nbsp;nm（Z&nbsp;切） | 细条 ¹ | SiO₂ | 1550&nbsp;nm | 61&nbsp;×&nbsp;80 |

- **薄膜**：LN 是薄膜铌酸锂，LT 是薄膜钽酸锂，后面的数是膜厚。没有另外标注的都是 X 切（晶体 Z 轴在膜面内、垂直于波导）；标"Z 切"的是 Z 切薄膜（晶体 Z 轴垂直于膜面）。所有族都沿晶体 Y 方向传播，埋氧层 4.7 µm，侧壁角 70°。
- **截面形状**：脊波导两侧留一层平板（LN 脊高 200 nm、平板 200 nm；LT 脊高 300 nm、平板 300 nm）；全刻蚀条把薄膜刻穿到埋氧层；细条是薄膜上半层整片去掉后、再把剩下的一半往下刻：LN 400（条高 200 nm）和 LN 600（条高 300 nm）刻穿到埋氧层，LT 600 Z 切的条高 280 nm、两侧留 20 nm 薄层。
- **上包层**：SiO₂ 上包层的顶面在薄膜原顶面以上 3 µm（LN 600、LT 和表里标了 1 µm 的一族为 1 µm）；"无"表示薄膜以上是空气。
- **网格**：顶宽 0.18–8.00 µm，每 10 nm 一个截面。¹ 细条族不等间距（LN 400：包层 3 µm 的 0.2115–1.20 µm，包层 1 µm 的 0.2017–1.20 µm；LN 600：0.182–1.00 µm；LT 600 Z 切：0.2025–1.00 µm）。LN 的三族只存 TE0 所在的那一类对称模式；LT 的这一族两类都存，各 40 个。
<!-- families:end -->

各族的层结构、波长和顶宽范围汇总在 [`families/index.json`](families/index.json)，可以用它查库里有没有要用的截面。

<p align="center">
  <img src="docs/img/lt600_ridge_1550_neff.jpg" width="820" alt="lt600_ridge_1550 前 8 列模式的有效折射率实部随顶宽的变化">
</p>

<p align="center"><sub><code>lt600_ridge_1550</code> 里前 8 列模式的有效折射率（实部）随顶宽的变化；每条曲线是库里的一列。Lumerical MODE 直接导出，用的是改用 Malitson 之前（SiO₂ 为 Palik 数据）的版本；换成现在的数据，图里各列的有效折射率变化不超过 7e-6，图上看不出。</sub></p>

<!-- materials:start -->
**材料数据**：所有族都用下面四种材料数据；每族在本族波长处用的值，也写在各族 README 的开头。

| 材料 | 用在哪里 | 数据来源 | 1310&nbsp;nm | 1550&nbsp;nm |
|---|---|---|---|---|
| LiNbO₃ | LN 各族的薄膜 | Zelmon 等，Sellmeier 公式 | n<sub>o</sub>&nbsp;2.219967<br>n<sub>e</sub>&nbsp;2.145121 | n<sub>o</sub>&nbsp;2.211111<br>n<sub>e</sub>&nbsp;2.137560 |
| LiTaO₃ | LT 族的薄膜 | Bond | n<sub>o</sub>&nbsp;2.12670<br>n<sub>e</sub>&nbsp;2.13036 | n<sub>o</sub>&nbsp;2.11895<br>n<sub>e</sub>&nbsp;2.12280 |
| SiO₂ | 埋氧层、上包层 | Malitson，熔融石英的 Sellmeier 公式 | 1.446804 | 1.444024 |
| Si | 衬底 | Palik，取自 Lumerical 材料库 | 3.506853 | 3.476380 |

出处：D. E. Zelmon, D. L. Small, D. Jundt, *J. Opt. Soc. Am. B* **14**, 3319 (1997)；W. L. Bond, *J. Appl. Phys.* **36**, 1674 (1965)；I. H. Malitson, *J. Opt. Soc. Am.* **55**, 1205 (1965)。

求解器：Ansys Lumerical MODE 2026 R1 的 FDE；例外是 `ln400_strip400_1310`、`ln400_strip400_air_1310`、`lt600_ridge_1310`（MODE 2025 R2 的 FDE），以及 `ln400_strip200_1310`、`ln400_strip200_clad1_1310`、`ln600_strip300_1550`、`lt600_zcut_strip280s20_1550`（模式取自 MODE 2025 R2 的 EME 格模式）。每族只在一个波长求解。

例外：`ln600_strip300_1550` 的 SiO₂ 用的是常数 1.444（上表 1550&nbsp;nm 的值取三位小数，低 0.000024）。

SiO₂ 是熔融石英的数据，不是沉积膜（PECVD、热氧化等）的实测值；你的工艺不同时，先核对折射率再用。
<!-- materials:end -->

## 方法

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/method.zh.dark.svg">
    <img src="docs/img/method.zh.svg" alt="器件切成若干段：段内每个模式乘传播相位，交界面乘由重叠矩阵得到的最近酉矩阵，全部连乘得到传输矩阵">
  </picture>
</p>

设器件经过 $`N`$ 个截面，每个截面保留 $`M`$ 个模式。输入端各模式的复振幅 $`\mathbf{a}_{\text{in}}`$ 到输出端 $`\mathbf{a}_{\text{out}}`$ 的传输矩阵是

```math
\mathbf{T} = \mathbf{P}_N\,\mathbf{U}_{N-1}\,\mathbf{P}_{N-1}\cdots\mathbf{U}_1\,\mathbf{P}_1,
\qquad
\mathbf{P}_k = \mathrm{diag}\!\left(e^{\,i k_0 n_{k,m} L_k}\right)
```

其中 $`k_0 = 2\pi/\lambda`$ 是真空波数，$`n_{k,m}`$ 是第 $`k`$ 个截面第 $`m`$ 个模式的有效折射率（复数，虚部给出损耗），$`L_k`$ 是第 $`k`$ 段的长度，$`\mathbf{U}_k`$ 是第 $`k`$ 和第 $`k+1`$ 个截面之间的交界面矩阵。从模式 $`n`$ 到模式 $`m`$ 的功率传输是 $`|T_{mn}|^2`$。

交界面矩阵从相邻截面的模式重叠得到。左侧截面第 $`n`$ 个模式和右侧截面第 $`m`$ 个模式的重叠是

```math
O_{mn} = \frac{\tfrac14\displaystyle\int\left(\mathbf{E}^{L}_{n}\times\mathbf{H}^{R*}_{m} + \mathbf{E}^{R*}_{m}\times\mathbf{H}^{L}_{n}\right)\cdot\hat{\mathbf{x}}\;\mathrm{d}A}{\sqrt{N^{R}_{m}\,N^{L}_{n}}},
\qquad
N = \tfrac12\,\mathrm{Re}\!\int\left(\mathbf{E}\times\mathbf{H}^{*}\right)\cdot\hat{\mathbf{x}}\;\mathrm{d}A
```

其中 $`\mathbf{E}`$、$`\mathbf{H}`$ 是模式的电场和磁场，上标 $`L`$、$`R`$ 表示左侧和右侧截面，$`\hat{\mathbf{x}}`$ 是传播方向，积分在整个截面上做，$`N`$ 是该模式携带的功率。

直接用 $`\mathbf{O}_k`$ 连乘是不行的。截面四周用完美匹配层（PML）时，求出的 $`M`$ 个模式里大部分是计算窗口里的辐射模，它们之间在功率意义上并不正交，$`\mathbf{O}_k`$ 的奇异值会超过 1（我们的验证例里是 1.3–1.7），连乘一百多级以后结果发散。本项目的做法是把每个 $`\mathbf{O}_k`$ 换成离它最近的酉矩阵：

```math
\mathbf{O}_k = \mathbf{W}\,\boldsymbol{\Sigma}\,\mathbf{V}^{\dagger}
\;\;\Longrightarrow\;\;
\mathbf{U}_k = \mathbf{W}\,\mathbf{V}^{\dagger}
```

即对 $`\mathbf{O}_k`$ 做奇异值分解，丢掉奇异值 $`\boldsymbol{\Sigma}`$，只留两个酉因子的乘积。这样每个交界面都不凭空多出功率，也不丢功率；损耗只来自有效折射率的虚部。

只算前向传播，不含反射。

## 验证到了什么程度

对照对象是一个薄膜钽酸锂偏振旋转器的渐变段：125 级宽度台阶，每个截面 20 个模式，波长 1550 nm。参考值由 Ansys Lumerical MODE 的 EME 求解器给出。下表里的"差"都是功率传输比例（0 到 1 之间的数）的绝对差。

| 对照内容 | 库外拼接与求解器的差 |
|---|---|
| 设计选定的结构，模式转换效率 | 小于 0.0001 |
| 同一结构，基模直通 | 0.0001 |
| 9 个对照结构（3 个结构，各取 0.9、1.0、1.1 倍长度） | 最大 0.0017 |
| 3640 个候选结构，各取 3 个长度，共 10920 个值 | 中位数 0.0002–0.0005；99&nbsp;% 在 0.0031 以内；最大 0.021–0.026，出现在转换效率本身很低的结构上 |

用时（我们的台式机上实测）：

| 做法 | 评估一个结构 |
|---|---|
| 求解器里重新求模再传播 | 约 27 分钟 |
| 求解器里复用已有模式，只重新传播 | 约 4 s |
| 本项目，Python 单进程连乘 | 1.0–1.5 ms |

<!-- validation:start -->
各族发布前又各自做了对照，逐点的数在各族的 `README.md` 和 `validation.json`。"斜率"是线性渐变的顶宽变化量除以长度，"差"仍是功率传输比例的绝对差。

**薄膜铌酸锂各族**和 Lumerical EME（渐变段分 100 格）比：顶宽 0.80 → 3.00 µm，斜率 0.011–0.11，19 个长度（20–200 µm）；`ln400_strip400_1310` 用的是 0.80 → 3.50 µm，斜率 0.013–0.14。表里是 19 个长度中最大的差。

| 族 | TE0 → TE0 | TM0 → TM0 | TM0 → TE1 |
|---|---|---|---|
| `ln400_rib_1310` | 0.000046 | 0.0017 | 0.0017 |
| `ln400_rib_air_1310` | 0.000082 | 0.0019 | 0.0018 |
| `ln400_rib_1550` | 0.000037 | 0.00089 | 0.00089 |
| `ln400_rib_air_1550` | 0.000068 | 0.0012 | 0.0013 |
| `ln400_strip400_1310` | 0.00042 | 0.00032 | 0.00016 |
| `ln400_strip400_air_1310` | 0.00068 | 0.00066 | 0.00047 |
| `ln400_strip400_1550` | 0.00045 | 0.00028 | 0.00020 |
| `ln400_strip400_air_1550` | 0.00032 | 0.0021 | 0.0015 |

`ln400_strip200_1310` 对照的是一根三段渐变（顶宽 0.21 → 0.30 → 0.60 → 1.20 µm），261 种段长组合：差的中位数 0.00038，全部不超过 0.0049；前两段都长于 10 µm 时不超过 0.0013。

`ln400_strip200_clad1_1310` 对照的是一根三段渐变（顶宽 0.20 → 0.30 → 0.60 → 1.20 µm），261 种段长组合：差的中位数 0.00043，全部不超过 0.0033；前两段都长于 10 µm 时不超过 0.0014。

`ln600_strip300_1550` 对照的是一根三段渐变（顶宽 0.18 → 0.30 → 0.60 → 1.00 µm），267 种段长组合：差的中位数 0.00067，全部不超过 0.0066；前两段都长于 10 µm 时不超过 0.0046。

`lt600_zcut_strip280s20_1550` 对照的是一根两段渐变（顶宽 0.20 → 0.35 → 1.00 µm），66 种段长组合：TE0 差的中位数 0.00032，全部不超过 0.0014，第一段 ≥ 40 µm、第二段 ≥ 20 µm 时不超过 0.00067；TM0 差的中位数 0.00079，全部不超过 0.0018，第一段 ≥ 40 µm、第二段 ≥ 20 µm 时不超过 0.0011。

**薄膜钽酸锂脊波导三族**和 3D FDTD（芯层覆盖网格 40/20/20 nm）比：三根线性渐变（0.50 → 4.00、1.00 → 4.00、0.18 → 1.00 µm），各 4 个长度，斜率 0.008–0.7。差随斜率变大，表里是每档斜率中各通道最大的差：

| 族（按斜率分档） | ≤&nbsp;0.09 | 0.15–0.175 | 0.30–0.35 | 0.60–0.70 |
|---|---|---|---|---|
| `lt600_ridge_1310` | 0.0020 | 0.011 | 0.025 | 0.048 |
| `lt600_ridge_1550` | 0.0019 | 0.0066 | 0.020 | 0.037 |
| `lt600_zcut_ridge_1550` | 0.0018 | 0.0064 | 0.019 | 0.037 |
<!-- validation:end -->

<table>
<tr>
<td width="50%" valign="top"><img src="docs/img/ln400_rib_1310_taper_vs_eme.jpg" alt="ln400_rib_1310 的 0.80 到 3.00 µm 线性渐变：库外拼接（线）与 Lumerical EME（点）"><br><sub><code>ln400_rib_1310</code>：0.80 → 3.00 µm 线性渐变。线是库外拼接，点是 Lumerical EME（渐变段分 100 格）。</sub></td>
<td width="50%" valign="top"><img src="docs/img/lt600_ridge_1550_taper_vs_fdtd.jpg" alt="lt600_ridge_1550 的 1.00 到 4.00 µm 线性渐变 TM0 到 TM0：库外拼接（线）与 3D FDTD（点）"><br><sub><code>lt600_ridge_1550</code>：1.00 → 4.00 µm 线性渐变，TM0 进、TM0 出。线是库外拼接，点是 3D FDTD。四个点的斜率从左到右是 0.6、0.3、0.15、0.075：斜率越大差得越多。图是改用 Malitson 之前的版本导出的；换成现在的数据，线和点的变化都不超过 4e-5，图上看不出。</sub></td>
</tr>
</table>

<sub>两张图都由 Lumerical MODE 直接导出。</sub>

建库时的两个结论：

- **宽度步长**：相邻截面的顶宽差 10 nm 时，上面 9 个对照结构的最大差是 0.0013；20–30 nm 时到 0.0025–0.0027；50 nm 时到 0.0046。所以数据按 10 nm 一个截面铺。
- **并行求模**：这种尺寸的截面，一个 FDE 任务开多线程不会变快；在一台 16 核 32 线程的台式机上同时开 32 个单线程任务，每小时能算约 1500 个截面，是单任务的 10 倍。

## 适用范围和已知限制

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/scope.zh.dark.svg">
    <img src="docs/img/scope.zh.svg" alt="线性渐变按斜率分三档：0.1 以内直接用，0.1 到 0.2 只用来筛选，更陡的不适用；另有四条提醒">
  </picture>
</p>

- 现有各族都是**单根波导的顶宽渐变**。双波导截面、弯曲、别的晶圆，用之前各需要一个有已知答案的对照。弯曲波导见姊妹项目 [bend-library](https://github.com/Bintomas/bend-library)（建设中）。
- 线性渐变按斜率（顶宽变化量除以长度）看：斜率不超过 0.1 时，库外结果与 3D FDTD 的差在 0.002 以内，可以直接用；0.1–0.2 适合筛选，定稿前回求解器复核；更陡的不适用。
- 最近酉矩阵把每个交界面强制成不丢功率，耦合到所存模式之外的辐射不计入。**辐射损耗是主要指标的结构**（很陡的渐变、端面、小半径弯曲）会被算得偏乐观：斜率 0.6–0.7 的渐变差到 0.017–0.037。
- **相位**：传输矩阵是复数，带相位。
  - 单看一个端口的相位没有意义（模式场的整体相位可以任取）；要比同一对端口之间的相位差，例如同一器件两个长度之间、或干涉仪两臂之间。
  - 拼接本身算出的相位随长度的变化和 Lumerical EME 对过：0.80 → 3.00 µm 的渐变、长度 20–200 µm，TE0 的差不超过 0.008 rad（`ln400_rib_1550`、`ln400_rib_air_1550`）。
  - 有效折射率本身还带着求模网格的误差；库和 EME 用同一套网格，上面的对照看不出来。在 `ln400_rib_1310` 上把垂直方向的网格从 10 nm 加密到 5 nm，TE0 的有效折射率变 4–9 × 10⁻⁵，TM0 变约 2 × 10⁻⁴，相当于每毫米 0.2–1 rad。两臂截面相同的干涉器件里这一项抵消；臂长不等，或者要算绝对相位（例如谐振位置）时，要把它计入。
  - 每族只有一个波长，给不出群折射率。
- **穿过偏振混合区的长渐变**：两个模式的有效折射率曲线互相避开的地方，模式转换量对两条曲线的最小间隔很敏感。基模直通不受影响。
  - 求模网格在脊附近是 10 nm × 10 nm；脊的侧壁落在网格里的位置随顶宽轮换，使这个间隔带有 0.4–0.5&nbsp;% 的不确定度。
  - 同一根渐变按四种"每 40 nm 取一个截面"的取法各算一遍，转换量最大相差：`lt600_ridge_1550` 的 1.00 → 4.00 µm 渐变 160 µm 长时 0.0024；`ln400_rib_1310` 的 0.80 → 3.00 µm 渐变 150 µm 长时 0.0033、200 µm 长时 0.0028。
  - 各族 `README.md` 的取法表里，"全部截面"一行的最小间隔是采样到的最小值，各取法一行是按相邻三点内插的值，两者不能直接比大小。
- 模式名按该截面的偏振成分取。在偏振混合区内名字不可靠，个别截面上一个名字会落到别的列；器件的输入、输出端不要取在混合区里。这些顶宽列在各族的 `README.md`。
- 贴着指标门槛的结构，库外的结果和求解器的结果可能落在门槛两侧（我们的样本里约 5&nbsp;%）。**最后定下来的结构要回到完整的求解器里复核一次。**
- 每一族数据只对它记录的那一套层结构、材料模型和波长有效。

## 怎么维护

- 每一族数据都由脚本驱动求解器生成。求解器版本和读回的实际设置随数据一起发布；生成脚本整理后加入。
- 发布之前做两道检查：一是用另一套独立写的代码，从导出的模式场重新算重叠矩阵，和库里的数比对；二是用这一族数据重算一个有已知答案的器件。
- 数据按族编版本号。已经发布的数据不悄悄改动：发现问题就发新版本，并在更新记录里写清楚哪里变了、差多少。
- 超过仓库大小限制的文件放在 Releases 里。

## 怎么补充和纠正数据

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/contribute.zh.dark.svg">
    <img src="docs/img/contribute.zh.svg" alt="补充一族数据的流程：开 Issue，提交数据，两道检查，发布">
  </picture>
</p>

欢迎三类贡献，都从 Issue 开始：

- **报告错误**：某个数和你的结果对不上。请写明是哪一族、哪个截面或哪个器件，你的参考结果是用什么算的（求解器、版本、设置），差多少。
- **补充数据**：新的晶圆、新的截面形状或新的波长。请先开 Issue 说明层结构、材料模型、波长和网格范围；提交时带上生成脚本、读回的求解器设置，以及一个有已知答案的对照。
- **改进方法**：对拼接代码的修改走 Pull Request，并附上回归测试的结果。

请不要提交你无权公开的工艺信息，也不要提交说不清来源的数据。

## 相关工作

把模式和重叠积分预先算成数据集、再在数据集上做本征模展开，这个思路已有发表：

> J. Song, Y.-I. Sohn, "Ultra-fast and accurate multimode waveguide design based on a dataset-based eigenmode expansion method," *Opt. Express* **33**(22), 46815 (2025). doi:[10.1364/OE.567425](https://doi.org/10.1364/OE.567425)，arXiv:[2504.11801](https://arxiv.org/abs/2504.11801)

本仓库的代码是独立编写的，没有使用该工作的代码。

## 版权与许可

Copyright © 2026 Bintomas 及贡献者。

- 代码采用 [MIT 许可](LICENSE)。
- 数据和文档采用 [知识共享 署名 4.0 国际许可（CC BY 4.0）](LICENSE-DATA)：可以自由使用、修改和再发布，但需要注明出处：

> Bintomas, mode-library, https://github.com/Bintomas/mode-library

库里的数据是仿真结果，不是实测值，按原样提供，不附带任何保证。

Ansys 和 Lumerical 是 Ansys, Inc. 的商标。本项目与 Ansys 没有关联，仓库里不包含任何 Ansys 软件或其附带文件；重新生成数据需要你自己的软件许可。
