# Fast_URA_SLL 局部极大筛选 Bug 记录

| 项 | 内容 |
| --- | --- |
| 日期 | 2026-06-16 |
| 涉及文件 | `core/Fast_URA_SLL.m` |
| 触发用例 | `examples/Test_mag_phase.mat`（16×16 `full_mag` 与 `full_phase`，`Mag = full_mag.*full_phase`，`d = 0.5`） |
| 现象 | 函数返回 `sll_dB = -28.95 dB`，且最高副瓣位置落在主轴 `(±0.31, 0) / (0, ±0.31)`，看起来"很靠近主瓣"。期望/经验值 ≈ −25.8 dB。 |
| 实际真实 2D SLL | **−23.46 dB**，位于 `(±0.155, ±0.160)` 的四对对角对称副瓣 |
| 修复后函数返回 | `sll_dB = -23.46 dB`（与 numpy 独立复现一致） |

---

## 1. 复现

```matlab
load('examples/Test_mag_phase.mat');     % 提供 full_mag, full_phase (均为 16×16 实矩阵)
Mag = full_mag .* full_phase;            % 实数激励
d   = 0.5;
[sll_dB, radiation_dB, u, v, info] = Fast_URA_SLL(Mag, d);
% bug 版本: sll_dB = -28.9504  info.sidelobeUV = [0.31, 0]  (或四个对称坐标之一)
% 修复版本: sll_dB = -23.4615  info.sidelobeUV = [0.155, 0.160] 的一个对称对
```

测试数据特征：

- `full_phase ∈ {-1, +1}`（二相相位编码），仅在四个角附近翻转：阵列角点 `(1,1),(1,16),(16,1),(16,16)` 以及 `(2,2),(2,15),(15,2),(15,15)` 共 8 个单元相位为 `-1`，其余为 `+1`。
- `full_mag` 是一个类 Taylor 的连续幅度锥削（最小值 0.199，最大值 1.0）。
- 合成后的 `Mag` 同时满足四重对称：`Mag == Mag.' == flipud(Mag) == fliplr(Mag)`。

---

## 2. 根因分析

### 2.1 原局部极大筛选算法（bug 版本）

```matlab
function peakMask = localMax2D(A)
    ...
    peakMask = peakMask & (A > neighbor);   % 严格大于
    ...
end
```

要求中心点 `A(i,j)` **严格大于** 周围全部 8 个 3×3 邻居。理论上对孤立峰是对的，但对**平台峰 / tied peaks** 完全失效。

### 2.2 对称激励 → AF 严格 y/z 对称 → 副瓣对角 tied

当 `Mag == Mag.'`，因为 `y == z`（同一索引序列）、`Ey == Ez`，于是

```
AF(u, v) = E_y(u).' · Mag · E_z(v)
AF(v, u) = E_y(v).' · Mag · E_z(u)
```

按矩阵代数 `AF(v,u) = AF(u,v)`，理论严格相等。在 MATLAB 的 BLAS（MKL）实现里，这两个值会**逐 bit 完全相等**（numpy/OpenBLAS 偶尔会差 ~1e-15，但 MATLAB 在这种结构里通常给出完全相等的结果）。

### 2.3 致命点：对角 tied 对在 3×3 网格里互为对角邻居

对你这份数据，副瓣对 `(u0, v0) = (0.155, 0.160)` 与 `(v0, u0) = (0.160, 0.155)` 在 `du = 0.005` 的网格上正好相差 `(+1, −1)` 一格，因此它们**互为 3×3 对角邻居**：

```
A(0.155, 0.160)  和  A(0.160, 0.155)  数值完全相等
```

严格 `>` 判定：

- 在 `(0.155, 0.160)` 处：邻居中包含 `(0.160, 0.155)`，值相等 → `A > neighbor` 为 `false` → **不被判为峰**；
- 在 `(0.160, 0.155)` 处：邻居中包含 `(0.155, 0.160)`，同理被淘汰。

四对对角副瓣（共 8 个网格点，−23.46 dB）**全部被静默丢弃**。算法继续向下找，找到次一档 `(0, ±0.31)` / `(±0.31, 0)` 处的 −28.95 dB 峰作为"第二高"，于是错误地返回 SLL = −28.95 dB。

### 2.4 用户期望的 −25.8 dB 是什么？

不是 2D 真实最高副瓣，而是**主切面 `v = 0` 切片**在 `u ≈ 0.21` 的电平：

```
u=0.20, v=0: rad = -26.0021
u=0.21, v=0: rad = -25.8204   ← 用户读到的 "−25.8 dB"
u=0.22, v=0: rad = -26.6437
```

但在完整 2D 方向图里，这个点**不是 2D 极大**。沿 `v` 方向：

```
u=0.205, v=0.000:  -25.7752   (沿 v 的局部极小)
u=0.205, v=0.005:  -25.7750
u=0.205, v=0.050:  -25.7633   (沿 v 的局部极大)
```

`±1` 相位翻转把真正的 2D 最高副瓣推离了主切面，沿着一条弯曲的副瓣脊从 `(0.21, 0)` 一直延伸到 `(0.155, 0.160)`，**脊顶才是 2D 真值 −23.46 dB**。

### 2.5 完整 2D 副瓣层级

用修复后的 regional-max 检测，前几档峰值（dB 相对于主瓣）：

| 类别 | 坐标 | 电平 | 备注 |
| --- | --- | --- | --- |
| 主瓣 | `(0, 0)` | 0 dB | |
| **对角副瓣** | `(±0.155, ±0.160)` 等 8 个 | **−23.46 dB** | 真实 2D SLL；旧版漏检 |
| 弯脊副瓣 | `(±0.205, ±0.050)` 等 8 个 | −25.76 dB | |
| 主切面副瓣 | `(±0.31, 0), (0, ±0.31)` | −28.95 dB | 旧版误返这一档 |
| 远端 | `(0.06, ±0.42)` 等 | −29.03 dB | |

---

## 3. 还有一处隐患：`-80 dB` 地板截断

```matlab
radiation_dB(visibleMask & radiation_dB < -80) = -80;   % 旧版
peakMask = localMax2D(radiation_dB);                    % 在被截断的图上找峰
```

可见区与不可见区的边界上，截断后 `-80 dB` 平台与外侧 `-Inf` 接壤，旧的"放弃严格""降级到 `>=`"分支会在这条边界上判出一圈伪 `-80 dB` 峰。对当前用例没影响（−28.95 远高于 −80），但对低 SLL 阵列会污染排序。一并清理。

---

## 4. 修复方案

### 4.1 `localMax2D` 改成 regional-max

```matlab
function peakMask = localMax2D(A)
    A(~isfinite(A)) = -Inf;

    Apad = -Inf(size(A,1)+2, size(A,2)+2);
    Apad(2:end-1, 2:end-1) = A;

    geMask = true(size(A));
    gtMask = false(size(A));

    for di = -1:1
        for dj = -1:1
            if di == 0 && dj == 0, continue; end
            neighbor = Apad((2:end-1)+di, (2:end-1)+dj);
            geMask = geMask & (A >= neighbor);
            gtMask = gtMask | (A >  neighbor);
        end
    end

    peakMask = geMask & gtMask & isfinite(A);
end
```

判峰规则：

- `geMask`：>= 所有 8 个邻居（允许 tied）；
- `gtMask`：至少有 1 个 `>`（排除完全平整的平台 / 地板）。

对 tied 对角对：两个点对彼此 `>=`，对其它 7 个邻居 `>`，于是 **两个都会被判为峰**，取最大即得真实 SLL。

### 4.2 峰检测移到未截断的 dB 图上做

```matlab
radiation_dB_full = 20*log10(fieldMag/maxField + realmin);
radiation_dB_full(~visibleMask) = -Inf;

radiation_dB = radiation_dB_full;
radiation_dB(visibleMask & radiation_dB < -80) = -80;   % 只用于绘图/输出

peakMask = localMax2D(radiation_dB_full);               % 不在截断图上找峰
```

绘图/返回值仍是截断后的 `radiation_dB`，行为对外不变。

### 4.3 删除 `localMax2DNonStrict` 兜底

新的 `localMax2D` 已经能稳定找到主瓣（全局最大永远满足 `>=` 全部 + `>` 至少一个），不再需要严格→非严格的两段式回退逻辑。

---

## 5. 回归验证

| 用例 | 旧版返回 | 修复后返回 | 备注 |
| --- | --- | --- | --- |
| `Test_mag_phase.mat`, `d=0.5` | **−28.9504 dB**（错） | **−23.4615 dB** | 对角副瓣 `(±0.155, ±0.160)`，与 numpy 独立计算一致 |
| 文档字符串 `taylorwin(16,4,−25)`，`Mag = ww.*ww.'`, `d=0.5` | −25.32 dB | **−25.32 dB** | 可分离 Taylor，主切面副瓣 `(±0.205, 0)`，符合 −25 dB 设计目标，无回归 |

---

## 6. 经验记录

1. **激励对称性会让 AF 在网格上产生 bit-exact 的 tied 副瓣对**；任何依赖严格 `>` 的局部极大算法都必须额外处理 tied 情况，否则会**静默给出偏低（偏好看）的 SLL**——这种 bug 不会抛错、不会打印警告，最危险。
2. **主切面 1D SLL ≠ 2D SLL**。当激励含相位翻转、子阵分块、量化相位等结构时，2D 最高副瓣经常跑到主切面以外。任何"理论副瓣电平"如果是按 1D Taylor 或主切面切片估出来的，应明确区别于 2D 真值。
3. **dB 地板截断要在峰检测之后做**，否则可见区边界会被造出一圈伪峰。
4. 调试这类问题时，先把所有 2D 局部极大按值排序前 20 个全打出来看，比单看一个 `sll_dB` 数字更能暴露算法行为。

---

## 7. 相关代码位置

- 函数源文件：`core/Fast_URA_SLL.m`
- 关键改动区间：原 `localMax2D` / `localMax2DNonStrict`（约 155–193 行）→ 替换为单个 regional-max 版本；
- 峰检测调用点：原约 92–104 行 → 改成在 `radiation_dB_full` 上做检测。
