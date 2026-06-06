# URA Radiation Pattern Calculation

用于矩形均匀平面阵列（Uniform Rectangular Array, URA）的理论方向图、峰值副瓣电平（SLL）和方向性系数快速计算。当前代码主要面向理想阵列因子模型，适合在阵列幅相优化、单元间距扫描、快速理论验证等场景中反复调用。

## 项目内容

| 文件 | 作用 |
| --- | --- |
| `core/Fast_URA_SLL.m` | 核心函数。直接在 `u-v` 方向余弦平面计算矩形平面阵列方向图，并搜索峰值副瓣电平。 |
| `core/DirectivityFromUV.m` | 根据 `Fast_URA_SLL` 输出的归一化 `u-v` 方向图计算方向性系数，单位 dBi。 |
| `examples/u_v_pattern_visualization.m` | 示例脚本。生成 16 x 16 Taylor 加权阵列，绘制 `u-v` 平面归一化方向图，并标注 SLL 和主波束方向。 |
| `examples/TwoD_cut_plane_plot.m` | 示例脚本。生成最大波束所在扫描平面的二维方向图切面。 |
| `core/Fast_URA_SLL.md` | `Fast_URA_SLL.m` 的详细中文说明，包括计算模型、输入输出、精度建议和适用范围。 |

推荐后续新增设计时采用类似结构：

```text
RadiationPattern_Cal/
├── core/
│   ├── Fast_URA_SLL.m
│   └── DirectivityFromUV.m
├── examples/
│   ├── u_v_pattern_visualization.m
│   └── TwoD_cut_plane_plot.m
├── 1.wideband low sidelobe/
├── 2.another design/
├── README.md
└── ...
```

各个设计文件夹只放该设计自己的参数、脚本、结果和图，不复制核心函数。

## 计算模型

代码假设阵列位于 `y-z` 平面，阵列法向为 `x` 方向。方向余弦 `u` 和 `v` 分别对应 `y`、`z` 方向，可见区域满足：

```math
u^2 + v^2 \leq 1
```

对于归一化阵元间距 `d`，阵列因子直接在指定 `u-v` 网格上计算：

```math
AF(u,v)=
\sum_m\sum_n w_{m,n}
\exp\left[j2\pi d(y_m u+z_n v)\right]
```

其中 `w_{m,n}` 来自输入激励矩阵 `Mag`。默认单元方向图采用：

```math
E_\mathrm{elem}(\theta)=\cos^n(\theta)
```

默认 `n = 1`。可见圆外区域不参与主瓣和副瓣搜索。

## 依赖

- MATLAB。
- 核心函数 `Fast_URA_SLL.m` 和 `DirectivityFromUV.m` 不依赖 Phased Array System Toolbox，也不依赖 Image Processing Toolbox。
- 示例脚本使用 `taylorwin` 生成 Taylor 加权窗，通常需要 Signal Processing Toolbox。若没有该函数，可以替换为自定义的幅相激励矩阵。

## 快速开始

在 MATLAB 中进入本目录后运行：

```matlab
addpath('core');

ww = taylorwin(16, 4, -25);
Mag = ww .* ww.';
d = 0.5;

[sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d);
D_dBi = DirectivityFromUV(radiation_dB, u, v);

fprintf('SLL = %.2f dB\n', sll_dB);
fprintf('Directivity = %.2f dBi\n', D_dBi);
disp(info);
```

绘制 `u-v` 平面方向图：

```matlab
run('examples/u_v_pattern_visualization.m')
```

绘制最大波束所在平面的二维切面：

```matlab
run('examples/TwoD_cut_plane_plot.m')
```

也可以直接让核心函数绘图：

```matlab
addpath('core');
[sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d, 1, 0.005, true);
```

如果脚本位于 `examples/` 或某个设计子文件夹中，例如 `1.wideband low sidelobe/`，可以在脚本开头加入：

```matlab
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'core'));
```

如果脚本仍在项目根目录，则使用：

```matlab
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'core'));
```

## 函数接口

```matlab
[sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d, n, du, flag)
```

参数说明：

| 参数 | 含义 | 默认值 |
| --- | --- | --- |
| `Mag` | 二维复激励矩阵，大小为 `M x N`。 | 必填 |
| `d` | 归一化阵元间距，单位为波长，例如 `0.5` 表示 `0.5 lambda`。 | 必填 |
| `n` | 单元方向图指数，对应 `cos(theta)^n`。 | `1` |
| `du` | `u-v` 网格采样间隔。 | `0.005` |
| `flag` | 是否绘制归一化 `u-v` 方向图。 | `false` |

输出说明：

| 输出 | 含义 |
| --- | --- |
| `sll_dB` | 峰值副瓣电平，相对于主瓣归一化，通常为负数。 |
| `radiation_dB` | 归一化场方向图，定义为 `20*log10(|E|/max(|E|))`。 |
| `u`, `v` | `u-v` 方向余弦采样向量。 |
| `info` | 主瓣、副瓣位置和采样参数等诊断信息。 |

方向性系数计算接口：

```matlab
D_dBi = DirectivityFromUV(radiation_dB, u, v)
```

## 采样精度建议

`du` 决定 `u-v` 平面的采样密度。`du` 越小，峰值副瓣越不容易漏检，但计算时间也会增加。

| 场景 | 建议 `du` |
| --- | --- |
| 快速优化 | `0.01` |
| 常规计算 | `0.005` |
| 最终验证 | `0.002` 或 `0.001` |

对于大间距阵列或副瓣较尖锐的情况，建议最终验证时使用更细的 `du`。

## 适用范围和限制

适用：

- 任意二维复激励矩阵 `Mag`。
- 正的归一化阵元间距 `d`。
- 可见 `u-v` 圆域内主瓣、副瓣和栅瓣的理论计算。
- 理想阵列因子加 `cos(theta)^n` 单元方向图模型。

未考虑：

- 阵元互耦。
- 真实单元方向图。
- 馈电网络损耗和相位误差。
- 边缘阵元环境差异。
- 结构散射和全波电磁效应。

因此，本项目更适合理论模型快速评估；若要和全波仿真或实测结果严格对比，应进一步引入真实单元方向图、互耦和馈电网络误差。

## 后续 GitHub 建仓建议

本地初始化仓库：

```powershell
git init
git add .
git commit -m "Initial URA radiation pattern calculation tools"
```

在 GitHub 创建一个空仓库后，关联远端并推送：

```powershell
git remote add origin https://github.com/<your-user>/<repo-name>.git
git branch -M main
git push -u origin main
```

如果后续希望别人直接复现实验结果，可以再补充：

- `figures/`：放 README 中展示的方向图图片。
- `LICENSE`：明确开源许可证。
- `tests/`：加入简单数值回归测试，例如均匀阵列或 Taylor 加权阵列的 SLL 参考值。
