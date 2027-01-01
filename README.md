# Zeng plots · 免疫序列绘图

四个绘图脚本放在 `row_plots/` 目录下。保留它们的相对位置，使用时只需加载对应的脚本。BCR、HLA 和 Peptide 会从同级的 `tcr_rows.R` 自动读取共用色表和导出工具。绘图依赖 R、ggplot2 以及项目内的脚本。

| 图形 | 脚本 | 绘图函数 | 数据与成图 |
| --- | --- | --- | --- |
| [TCR](#tcr) | [tcr_rows.R](row_plots/tcr_rows.R) | `plot_tcr_rows()` | [CSV](example/tcr.csv) · [PNG](example/tcr.png) · [PDF](example/tcr.pdf) |
| [BCR](#bcr) | [bcr_rows.R](row_plots/bcr_rows.R) | `plot_bcr_rows()` | [CSV](example/bcr.csv) · [PNG](example/bcr.png) · [PDF](example/bcr.pdf) |
| [HLA](#hla) | [hla_rows.R](row_plots/hla_rows.R) | `plot_hla_rows()` | [CSV](example/hla.csv) · [PNG](example/hla.png) · [PDF](example/hla.pdf) |
| [Peptide](#peptide) | [peptide_rows.R](row_plots/peptide_rows.R) | `plot_peptide_rows()` | [CSV](example/peptide.csv) · [PNG](example/peptide.png) · [PDF](example/peptide.pdf) |

## 快速开始

从项目根目录执行以下代码可重现全部示例。输入数据、四组 PNG 和单页矢量 PDF、配色对照图都在 [example/](example/) 中。重新运行会覆盖同名示例图，不修改输入表。

```r
# 如尚未安装 ggplot2，可先运行 install.packages("ggplot2")
source("example/example.R")
p_tcr
p_bcr
p_hla
p_peptide
```

也可以在终端运行 `Rscript example/example.R`。绘图使用现成 CSV，无需下载数据库或安装 Python。完整测试命令为 `Rscript tests/run.R`。

只画一类图时，直接加载根目录中对应的 R 文件。例如下方用自己的肽表替换 `example/peptide.csv` 即可。

```r
source("row_plots/peptide_rows.R")
dat <- read.csv("example/peptide.csv", stringsAsFactors = FALSE)
p <- plot_peptide_rows(dat, palette = "rasmol")
save_peptide_rows(p, "my_peptides.pdf", width = 6)
```

四个绘图函数都返回 ggplot 对象。导出时宽度按英寸指定，高度自动适配。默认使用 RasMol，所有函数共用[五套配色](#配色)。

## TCR

用 R 和 ggplot2 绘制单链或配对的 TCR 氨基酸序列。每个残基占一个等宽色块，按输入顺序逐行显示。顶部可放一组共享的 CDR1 和 CDR2，底部是逐行的 CDR3。

![示例图](example/tcr.png)

[示例 CSV](example/tcr.csv) 按 PDB 编号配对 TRA 和 TRB，图中按表位来源分组。原始 `mhc_a` 列保留 `HLA-B*27`，另用 `hla` 列记录[肽图示例](#peptide)核实的 `HLA-B*27:05`。

| PDB | 表位 | 表位来源 |
| --- | --- | --- |
| [4G8G](https://www.rcsb.org/structure/4G8G) | `KRWIILGLNK` | HIV-1 |
| [4G9F](https://www.rcsb.org/structure/4G9F) | `KRWIIMGLNK` | HIV-1 |
| [7N2S](https://www.rcsb.org/structure/7N2S) | `TRLALIAPK` | HomoSapiens |
| [7N2N](https://www.rcsb.org/structure/7N2N) | `TRLALIAPK` | HomoSapiens |

4G8G 和 4G9F 的两条链序列相同，表位第 6 位分别为 L 和 M，因此各占一行。两组使用不同的 V 基因，示例只画所提供的 CDR3。

### 使用自己的数据

```r
source("row_plots/tcr_rows.R")
dat <- read.csv("example/tcr.csv", stringsAsFactors = FALSE)
dat$group <- dat$epitope_species
p <- plot_tcr_rows(dat)
print(p)
save_tcr_rows(p, "my_tcr.pdf", width = 7.5)
save_tcr_rows(p, "my_tcr.png", width = 7.5, dpi = 600)
```

每行对应一个样本或克隆。列名使用小写，保留原始行序。

| 列 | 内容 |
| --- | --- |
| `id` | 必填，左侧显示的行名 |
| `cdr3a`、`cdr3b` | α、β 链的氨基酸序列。每行至少提供一条链。只画单链时只传对应的序列列 |
| `trav`、`traj`、`trbv`、`trbj` | 可选，V 和 J 基因名。传入完整名称，如 `TRBV9`、`TRBJ2-3`，默认显示为 `BV9-`、`-BJ2-3` |
| `group` | 可选，相邻行的分组值变化时插入留白 |
| `gap_after` | 可选，数值，单独指定某行下方的额外留白。用 `NA` 沿用分组间距 |

序列会去掉空白并转为大写。函数从左端起排，不会执行序列比对。输入中的 `-` 和 `.` 各占一个白底位置，未指定颜色的字符使用浅灰底。若缺一条链，可用 `NA` 或空字符串表示，同时留空该链的基因列。

### 可选的表头和星号

下面仅取 V 基因相同的两行演示标记位置。星号只演示排版。

```r
pair <- subset(dat, trav == "TRAV21" & trbv == "TRBV9")
marks <- data.frame(region = "cdr3b", row = 2, pos = 8)
p <- plot_tcr_rows(pair, marks = marks)
print(p)
```

- 有已知的 CDR1 和 CDR2 时，可传入 `header = list(a = c(v = v_gene, cdr1 = seq1, cdr2 = seq2))`。其中三个变量分别为 V 基因名和两段序列。β 链用 `b`，两条链可独立设置。每条链仅显示一个公共表头，函数不根据 V 基因推断序列。
- `marks` 每行标记一个位置。`region` 取 `cdr1a`、`cdr2a`、`cdr3a` 或对应的 b 链名称。`row` 是输入表中的行号，仅 CDR3 需要。`pos` 从该段序列的第 1 个字符开始计数，包含显式空位。可加 `label` 列替换默认的星号。
- `group_gap` 和 `row_gap` 按一个色块的宽度计量。默认值分别为 2 和 0.15。带标记的行会自动留足空间。
- 用 `short_genes = FALSE` 保留完整基因名。用 `bar_colours = c(a = "#C4982F", b = "#2698B6")` 设置顶部两条链的背景条颜色。
- 返回值为 ggplot 对象。导出时 `width` 的单位为英寸，高度按行数和列宽自动计算。用 `family` 设置字体。中文标签可使用支持中文的本地字体，PDF 可传 `device = grDevices::cairo_pdf`。

## BCR

[示例 PNG](example/bcr.png) 和 [矢量 PDF](example/bcr.pdf) 将重轻链 CDR3 配对图、重链三个 CDR、轻链三个 CDR 放在同一页。金色横线标出重链，蓝色横线标出轻链。字母底色沿用 TCR 的 RasMol 色表。

![四个抗体的 CDR 配对图](example/bcr.png)

```r
source("row_plots/bcr_rows.R")
dat <- read.csv("example/bcr.csv", stringsAsFactors = FALSE)
p <- plot_bcr_rows(dat)  # 并排显示 CDR-H3 和 CDR-L3
print(p)
save_bcr_rows(p, "paired.pdf", width = 7.5)
```

| 参数 | 功能 |
|---|---|
| `mode = "cdr3"` | 默认模式，每行一对 CDR-H3 和 CDR-L3 |
| `mode = "all"` | 重链和轻链上下分区，各自按行显示 CDR1、CDR2、CDR3 |
| `mode = "both"` | 在完整分区图上方加配对图。单链时只画完整分区 |
| `chains` | 按输入列自动识别。传 `"h"` 或 `"l"` 单独画重链或轻链 |
| `palette` | 默认 `"rasmol"`，另有 `"zappo"`、`"taylor"`、`"pastel"`、`"okabe_ito"`。支持命名颜色向量。见[配色对照](example/palettes.png) |
| `show_genes`、`show_alleles` | 默认显示基因名，隐藏等位基因后缀。可分别设置为 FALSE、TRUE 调整 |
| `group_gap`、`row_gap` | 组间和行间的额外留白，按单个残基宽度计量 |
| `marks` | 数据框列为 `region`、`row`、`pos`，可加 `label` 替换星号。行号和段内显示位置从 1 开始，显式空位占一格 |

```r
# 单独查看重链，标记第 1 行 CDR-H3 中的第 4 个字符
marks <- data.frame(region = "cdr3h", row = 1, pos = 4)
plot_bcr_rows(dat, mode = "all", chains = "h", palette = "pastel", marks = marks)
```

### 数据列

[示例 CSV](example/bcr.csv) 中一行对应一个配对记录。自行导入时保留已知的配对关系，函数按输入顺序绘图，不进行链配对、序列比对或 CDR 边界推断。

| 列 | 内容 |
|---|---|
| `id` | 必填，抗体、样本或克隆名称 |
| `cdr3h`、`cdr3l` | 每行至少有一条所选链的 CDR3。允许另一条链缺失，用空字符串或 NA 保持对应位置空白 |
| `cdr1h`、`cdr2h`、`cdr1l`、`cdr2l` | 完整模式还需提供所选链的这两列。每行独立显示 |
| `ighv`、`ighd`、`ighj` | 可选重链 V、D、J 注释。D 基因仅显示已有注释 |
| `v_light`、`j_light` | 可选轻链 V、J 注释，可混排 IGKV/IGKJ 和 IGLV/IGLJ |
| `light_type` | 可选 IGK、IGL 或 Kappa、Lambda。缺省时尝试从轻链基因前缀识别，若注释冲突会报告行号 |
| `isotype`、`group`、`gap_after` | 可选的抗体类别、分组和逐行额外留白。组值变化时插入间隔，`gap_after` 可单独覆盖，NA 沿用默认值 |

输入使用单字母氨基酸。显式的 `-` 和 `.` 留白占位，未知字母为浅灰。注意统一各行的 CDR 定义。若输入是包含两端保守残基的 junction，函数会保留原始字符。

### 示例来源

示例来自 RCSB PDB 中公开的抗体 Fab 结构，用于展示重轻链可变区，未使用单细胞测序或膜型 BCR 观测数据。下表数字为 PDB 聚合物实体编号。

| 抗体 | PDB | 重链实体 | 轻链实体 | 轻链类型 |
|---|---|---|---|---|
| Trastuzumab | [1N8Z](https://www.rcsb.org/structure/1N8Z) | 2 | 1 | κ |
| Pertuzumab | [1S78](https://www.rcsb.org/structure/1S78) | 3 | 2 | κ |
| Aducanumab | [6CO3](https://www.rcsb.org/structure/6CO3) | 2 | 1 | κ |
| Belimumab | [5Y9J](https://www.rcsb.org/structure/5Y9J) | 2 | 1 | λ |

用 [ANARCI](https://pypi.org/project/ANARCI/) 对 8 条链编号，按 [IMGT 定义](https://imgt.org/IMGTScientificChart/Nomenclature/IMGT-FRCDRdefinition.html) 提取 27–38、56–65、105–117 位，包含插入位，去掉编号空位。CDR3 不含 104 和 118 位的保守残基。图上位置为段内显示序号，无法直接读取 IMGT 编号。

V/J 为 ANARCI 在人胚系库中给出的近似匹配，尤其对于人源化抗体，不能据此确定原始重排或体细胞突变数。示例未推断 D 基因和抗体类别。

#### 可选的示例重建

下载 [RCSB FASTA](https://www.rcsb.org/fasta/entry/1N8Z,1S78,5Y9J,6CO3/display) 后，可用 [build_bcr.py](example/build_bcr.py) 重新生成 CSV。此次使用 ANARCI 2026.2.13.2、Biopython 1.85 和 HMMER 3.4。需确保 PATH 中的 hmmscan 指向原生可执行文件，输出首行的程序名应为 hmmscan。

```sh
python3 example/build_bcr.py /path/to/4Fab.fasta
Rscript example/example.R
Rscript tests/run.R
```

## HLA

每行一个亚型，每列一个成熟蛋白位点。差异图的第一行是全彩参照行（Ref.）。其余行中，灰字表示与参照相同，彩色粗体表示不同。近白色的差异残基另加细边框。颜色沿用 TCR 图的氨基酸配色，不代表效应大小。列间距相等，列号按原蛋白位置标注。

![HLA-B27 三种视图，覆盖 α1、α2 和 α3](example/hla.png)

示例中的 `combine_hla_rows(hla_diff, hla_all, hla_focus)` 按相同的残基尺寸纵向拼图。

| 面板 | 比较范围 |
| --- | --- |
| A 差异图 | 7 个亚型，α1、α2、α3 的 11 个差异位点 |
| B 全彩图 | 同一组亚型和位点，所有已知残基都上色 |
| C 精简图 | 4 个亚型，第 77、114、116、152、211 位 |

```r
source("row_plots/hla_rows.R")
dat <- read.csv("example/hla.csv", stringsAsFactors = FALSE)
p <- plot_hla_rows(dat, positions = c(77, 114, 116, 152, 211),
                   reference = "HLA-B*27:05")
print(p)
save_hla_rows(p, "my_hla.pdf", width = 3.5)
```

- 输入为宽表。`allele` 是唯一的行名，`pos77`、`pos114` 等列写单字母氨基酸。可保留其他元数据列。输入前需确认各行采用相同编号，函数不做序列比对。
- `positions` 为升序位点向量。省略时绘制全部 `pos数字` 列，本例会包括 α3 的第 211 位。默认按 I 类 HLA 成熟重链的 1–90、91–182 和 183–274 分组。其他编号体系请设置 `domains = FALSE`。
- `reference` 默认第一行。其余行按输入顺序显示。`mode = "differences"` 为参照行和与参照不同的格子上色。`mode = "all"` 为所有已知残基上色。
- 缺失值、空串和 `?` 显示为白底问号，`X` 保留为白底 X。差异模式要求参照在所选位点都有已知字符。`-` 表示已对齐的缺口。
- 默认使用 RasMol 配色（`palette = "rasmol"`）。`names(hla_palettes())` 列出五种[可选配色](example/palettes.png)。也可传入以残基字母为名的颜色向量。通过 `text_colour` 统一字色。
- 函数返回 ggplot 对象。导出宽度单位为英寸，高度按行列自动计算。PNG 默认 300 dpi。

### 本地数据库与示例编号

已保存 [IPD-IMGT/HLA 官方发布版](https://www.ebi.ac.uk/ipd/imgt/hla/download/) 3.66.0（2026-10-14）的[完整快照](database/IMGTHLA-3660/)，共 539 个文件，约 1.63 GB。所有文件均已与下载时官方 Latest 分支的文件清单逐一校验。保留官方 ZIP 文件及[许可说明](database/IMGTHLA-3660/LICENCE.md)。数据库目录已从 Git 跟踪中排除，绘图只需本地示例 CSV。

- [各基因座 FASTA](database/IMGTHLA-3660/fasta/) 和 [全部蛋白序列](database/IMGTHLA-3660/hla_prot.fasta)
- [完整数据库记录](database/IMGTHLA-3660/hla.dat.zip) 和 [等位基因表](database/IMGTHLA-3660/Allelelist.txt)
- [预计算比对](database/IMGTHLA-3660/alignments/) 和 [版本信息](database/IMGTHLA-3660/release_version.txt)

[示例表](example/hla.csv) 从本地 [B_prot.fasta](database/IMGTHLA-3660/fasta/B_prot.fasta) 按登录号提取。每个二字段亚型选一条完整代表记录，`record` 和 `accession` 保留该版本的名称和登录号。脚本核对了这 7 条序列的长度与成熟链起始片段，去除 24 个残基的信号肽，按成熟链首位为 1 编号。这个偏移仅适用于本例已核对的记录。

这 7 条成熟蛋白共有 11 个差异位点，其中第 211 位属于 α3。精简图保留[文献讨论的 4 个位点](https://pmc.ncbi.nlm.nih.gov/articles/PMC5518471/)，并加入 211 以展示 α3。具体差异取决于所选亚型。

在项目根目录运行以下命令可从本地数据库重新生成示例表、绘图并测试。第一条命令覆盖示例表，也可在命令末尾指定其他版本的 B_prot.fasta 路径。

```sh
Rscript example/build_hla.R
Rscript example/example.R
Rscript tests/run.R
```

本次快照的 Git tree 为 `d972ae287948dc2e5468a40ff3b3d27227541189`，B_prot.fasta 的 SHA-256 为 `b2e63781443385c38931222dcf9506c45c6d70a222290002b45b9caadd9282b6`。

## Peptide

按行显示肽序列，支持按末端对齐、与指定参照逐列比较、标记残基和分组。默认使用 RasMol，返回 ggplot 对象。

![HLA-B*27:05 多肽及 KK10 差异图](example/peptide.png)

```r
source("row_plots/peptide_rows.R")
dat <- read.csv("example/peptide.csv", stringsAsFactors = FALSE)

# 全彩，按 N 端对齐
p <- plot_peptide_rows(dat, id_title = "PDB")

# 仅比较前两条等长肽，参照行完整着色，其他行突出差异
q <- plot_peptide_rows(dat[1:2, ], mode = "differences", reference = "4G8G",
                       id_title = "PDB")
print(q)
save_peptide_rows(combine_peptide_rows(p, q), "comparison.pdf", width = 6)
```

### 输入与对齐

[示例 CSV](example/peptide.csv) 每行一条记录，必填 `id` 和 `peptide`。也可以直接使用 `example/tcr.csv`，其中的 `epitope`、`epitope_species` 分别对应 `peptide`、`source`。HLA 优先读取 `hla` 列，缺少该列时读取 `mhc_a`。不提供来源或 HLA 时隐藏相应列。读取包含二肽 NA 的表格时可用 `read.csv(..., na.strings = "")`，避免将其识别为缺失值。

HLA 标签显示到两个字段。`HLA-B*27:05`、`B*27:05`、`HLA-B*27:05:02:01` 和 `HLA-B2705` 均显示为 `HLA-B*27:05`。各字段保留完整数字，基因名后加星号，字段间使用冒号。只提供 `HLA-B*27` 等低分辨率信息时，函数提示需要补充亚型的行号，不推断缺失字段。

| 参数 | 效果 |
| --- | --- |
| `align = "N"` | 默认从 N 端左对齐，列号为 P1、P2 等 |
| `align = "C"` | 从 C 端右对齐，C 为末位，C-1 为倒数第二位 |
| `align = "both"` | 每行前半段左对齐，后半段右对齐，奇数长度的中间残基归左侧。短肽中部留白 |
| `mode = "differences"` | 默认参照首行。传入 `reference` 指定唯一 ID，该行置顶、加粗、全彩。其余行只突出与其不同的已知残基 |
| `show_positions`、`show_length` | 分别控制位置表头和长度列。长度只统计字母 |
| `group_gap`、`row_gap` | 控制分组和逐行留白。输入列 `group` 变化时增加间隔，`gap_after` 可逐行覆盖，NA 沿用默认值 |
| `palette` | 默认 `"rasmol"`。另有 `"zappo"`、`"taylor"`、`"pastel"`、`"okabe_ito"` 和自定义命名颜色向量。见[色表](example/palettes.png) |

末端对齐只调整展示位置，不进行生物学序列比对。差异模式要求各行显示宽度相同。若输入已比对序列，可用 `-` 或 `.` 表示显式缺口，此时表头改用对齐列号。X、B、Z、J 作为不确定残基处理。

#### 标记与组合

```r
marks <- data.frame(row = 2, pos = 6, label = "*")
plot_peptide_rows(dat, align = "both", marks = marks)
```

`row` 按输入表原始行号计数，`pos` 从该行 N 端第一个残基开始，均从 1 起算。显式缺口和排版留白不计入位置，省略 `label` 时默认星号。使用 `combine_peptide_rows(p, q)` 纵向拼图，`save_peptide_rows()` 按比例导出，宽度为英寸，PNG 默认 300 dpi。

### 示例记录

示例沿用 [TCR 示例表](example/tcr.csv) 的肽序列。四条记录的 HLA 均为 `HLA-B*27:05`。[4G8G](https://www.rcsb.org/structure/4G8G) 和 [4G9F](https://www.rcsb.org/structure/4G9F) 的结构标题标注 B2705，7N2S 和 7N2N 的亚型见[结构汇总表第 75 和 70 项](https://pmc.ncbi.nlm.nih.gov/articles/PMC11298609/pdf/#page=4)。面板 A 保留四个 PDB 编号，其中 [7N2S](https://www.rcsb.org/structure/7N2S) 与 [7N2N](https://www.rcsb.org/structure/7N2N) 对应相同的九肽。面板 B 只比较 [4G8G](https://www.rcsb.org/structure/4G8G) 和 [4G9F](https://www.rcsb.org/structure/4G9F)，突出第 6 位的 L 和 M。

## 配色

![五套配色对比](example/palettes.png)

| `palette` | 适用场景 |
| --- | --- |
| `rasmol` | 默认，[RasMol Amino](https://dav.lbl.gov/archive/NERSC/Software/rasmol/help/doc/rasmol.html) 氨基酸色表 |
| `zappo` | 按侧链性质分组 |
| `taylor` | 20 种标准氨基酸分别设色 |
| `pastel` | 保留 RasMol 分组，使用柔和浅色 |
| `okabe_ito` | 按 Zappo 分组，采用 Okabe–Ito 色系 |

字色自动根据底色切换黑白。传入 `text_colour = "black"` 可统一使用黑字。也可以直接修改命名颜色向量。

```r
source("row_plots/tcr_rows.R")
dat <- read.csv("example/tcr.csv", stringsAsFactors = FALSE)
cols <- tcr_palettes()$rasmol
cols[c("D", "E")] <- "#FC8D8D"
plot_tcr_rows(dat, palette = cols)
```
