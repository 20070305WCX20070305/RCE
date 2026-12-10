# RCE — 一维辐射对流平衡模型

> 状态：**可运行的简化 MVP**。默认配置可得到地球平衡态 `Ts ≈ 288 K`、`OLR ≈ 240 W/m²`，并可在火星、金星、泰坦上运行。
>
> 最后更新：2026-11-30

面向运行者的中文说明（参数调整、数据需求、计算原理和结果读取）见 [`使用指南.md`](使用指南.md)。

---

## 1. 项目目标与当前状态

### 1.1 目标

用一维单柱模型求取行星大气的**辐射—对流平衡**（Radiative-Convective Equilibrium, RCE）：

- 给定重力、大气成分、表面气压、恒星辐照、反照率等边界条件；
- 计算长波辐射传输、短波吸收、对流调整和地表能量平衡；
- 得到温度、湿度、辐射通量随气压/高度的分布；
- 比较地球、火星、金星、泰坦等不同行星的平衡态；
- 保持模块化，便于后续加入更真实的辐射带、湿对流、云和地表通量。

### 1.2 已实现内容

| 模块 | 状态 | 说明 |
|---|---|---|
| 配置 | 完成 | 四颗行星的物理量、网格、辐射、对流、数值参数；支持嵌套 override |
| 常数 | 完成 | 普适常数、`g/Rs/Rv/epsilon/cv/kappa/Gamma_d/Te/Fabs` |
| 网格 | 完成 | 严格几何层厚气压网格；层界/层中心高度 |
| 热力学 | 完成 | 饱和蒸气压、混合比、位温、相当位温、干/湿直减率 |
| 长波辐射 | 完成（简化） | 分带 Planck、光学厚度、双流、地表反射、辐射加热率 |
| 短波辐射 | 完成（简化） | 给定大气吸收比例，按质量分配，剩余到达地表 |
| 对流 | 完成（默认干对流） | 干对流迭代调整；湿对流分支可选，但默认不启用 |
| 数值 | 完成 | `ode15s` 时间块积分、自适应/固定时间块、二分法、收敛判据 |
| 求解器 | 完成 | 辐射积分 + 每块对流调整 + 地表能量平衡 + TOA 闭合 |
| 入口/IO | 完成 | `main.m`、`compare.m`、`.mat/.csv` 保存、剖面绘图 |
| 测试 | 完成 | `tests/run_tests.m`，覆盖网格、辐射、短波、二分法、地球 RCE |

### 1.3 默认结果（本机 MATLAB R2024b）

| 行星 | `Ts` (K) | `Te` (K) | `OLR` (W/m²) | `F_TOA,net` (W/m²) | 收敛 |
|---|---:|---:|---:|---:|---|
| Earth | 288.37 | 255.03 | 239.88 | 0.0009 | 是 |
| Mars | 231.09 | 209.81 | 109.88 | ~0.000 | 是 |
| Venus | 589.82 | 229.11 | 156.26 | 0.020 | 是 |
| Titan | 89.65 | 82.53 | 2.63 | 0.003 | 是 |

说明：

- 地球参数是标定过的，`Ts/OLR` 与目标值接近；
- 火星、泰坦为定性结果；
- 金星未做真实标定，`Ts` 低于实际约 737 K，仅用于验证多行星流程；
- 默认模型使用“干对流 + 均匀混合背景吸收体”，不是完整的水汽/云模型。

### 1.4 非目标

- 三维动力学、环流、纬度/经度变化；
- 云微物理、气溶胶、光化学；
- 逐线光谱、真实气体吸收带数据库；
- 天气预报级别精度。

---

## 2. 快速开始

在 MATLAB 中把仓库根目录加入路径，然后：

```matlab
addpath(genpath(pwd));

% 1) 地球默认算例
st = main('earth');

% 2) 指定行星
stMars = main('mars');

% 3) 临时覆盖参数
ov = struct('radiation', struct('kappa', 0.05));
stTest = main('earth', ov);

% 4) 多行星比较
compare();

% 5) 自动化测试
run('tests/run_tests.m');
```

输出文件位于 `output/`：

```text
output/
├─ earth_rce.mat
├─ earth_rce_profile.csv
├─ earth_profile.png
├─ compare_profiles.png
└─ ...
```

`main` 的返回结构 `st` 包含：

```matlab
st.p_lev       % 1×(N+1) 层界气压
st.p_center    % 1×N     层中心气压
st.z_center    % 1×N     层中心高度
st.T           % 1×N     层中心温度
st.Ts          % scalar  地表温度
st.r           % 1×N     混合比
st.tau         % nb×N    光学厚度
st.F_up        % 1×(N+1) 总向上通量
st.F_down      % 1×(N+1) 总向下通量
st.OLR         % scalar  出射长波
st.F_toa       % scalar  TOA 净通量（平衡目标为 0）
st.F_abs       % scalar  TOA 吸收太阳辐射
st.converged   % logical
st.iter        % 时间块数
st.days        % 模拟天数
st.residual    % dT/dTs/dF 残差
st.history     % 每个时间块的历史
```

---

## 3. 物理模型

### 3.1 基本假设

1. 一维单柱、平面平行大气；
2. 静力平衡、理想气体；
3. 长波用双流近似，短波用简化吸收剖面；
4. 默认干对流；湿对流代码可选，但默认关闭；
5. 地表无热惯性，由地表能量平衡诊断 `Ts`；
6. 不考虑云、气溶胶、散射和大气动力学；
7. 相对湿度可设为 0（默认，用均匀混合吸收体）或正值（水汽实验）。

### 3.2 热力学关系

```text
dp/dz = -rho*g
p = rho*Rs*T
theta = T*(p0/p)^kappa
kappa = Rs/cp
es(T) = e0*exp[L/Rv*(1/T0 - 1/T)]
rs = epsilon*es/(p-es)
r  = epsilon*RH*es/(p-RH*es)
epsilon = Mv/M
Gamma_d = g/cp
Gamma_w = g/cp*[1+L*rs/(Rs*T)]/[1+L^2*rs/(cp*Rv*T^2)]
theta_e ≈ theta*exp(L*r/(cp*T))
```

层界高度：

```text
z(k+1)-z(k) = Rs*T_avg(k)/g * ln(p(k+1)/p(k))
```

`grid.height` 返回层中心高度 `z_center` 和层界高度 `z_lev`，均相对地表、按自顶向下排列。

### 3.3 长波辐射

把红外谱分成 `nb` 个带，`f_i` 为发射权重，`sum(f_i)=1`。

```text
B_i(T) = f_i*sigma*T^4
Delta_tau(i,k) = kappa_i*q(i,k)*Delta_p(k)/g
Trans(i,k) = exp(-beta*Delta_tau(i,k))
S(i,k) = (1-Trans(i,k))*B_i(T(k))
```

向下、向上递推：

```text
F_down(i,k+1) = Trans(i,k)*F_down(i,k) + S(i,k)
F_up(i,k)     = Trans(i,k)*F_up(i,k+1) + S(i,k)
```

边界：

```text
F_down(i,1) = 0
F_up(i,N+1) = f_i*emis*sigma*Ts^4
            + (1-emis)*F_down(i,N+1)
```

总通量为各带之和。`emis` 为地表发射率，`beta` 为双流扩散因子（默认 1.66）。

### 3.4 短波辐射

当前短波模块是简化参数化，不是分带短波：

```text
F_down_sw(1) = Fabs = (1-alpha)*S0/4
S_abs(k) = f_atm*Fabs*w(k)
F_down_sw(k+1) = F_down_sw(k) - S_abs(k)
```

其中 `f_atm` 是大气吸收比例（`sw_fatm`），`w(k)` 默认按气层质量 `Delta_p` 归一化，也可由 `sw_profile` 给定。剩余 `(1-f_atm)*Fabs` 到达地表。

### 3.5 辐射加热率

```text
F_net = F_up - F_down
dT/dt = (g/cp)*[F_net(k+1)-F_net(k)]/Delta_p(k)
```

`p` 向下增加，索引 1 为大气顶，`N+1` 为地表。`radiation.heatingRate` 同时处理长波和短波总通量。

### 3.6 地表能量平衡

无地表热惯性时：

```text
S_surf + F_down_LW(N+1) = F_up_LW(N+1)
F_up_LW(N+1) = emis*sigma*Ts^4 + (1-emis)*F_down_LW(N+1)
```

因此：

```text
Ts = [(S_surf + emis*F_down_LW)/(emis*sigma)]^(1/4)
```

`solver.surfaceBalance` 实现该诊断。注意：默认模型没有感热/潜热湍流通量，因此最低层空气温度可以低于地表“皮温”；这是本简化模型的主要局限之一。

### 3.7 对流调整

**干对流（默认）**：对每个连续不稳定层段，即

```text
theta(k+1) - theta(k) > critical_point
```

保持质量加权平均位温不变，重算温度：

```text
theta_mean = sum(theta*dm)/sum(dm)
T_new(k) = theta_mean*(p(k)/p0)^kappa
dm(k) = Delta_p(k)/g
```

`convection.adjust` 会反复调用单次调整，直到满足判据或达到 `maxIter`。

**湿对流（可选）**：用相当位温 `theta_e` 做分段调整，并在每次调整后加一个均匀温度修正，使柱质量加权 `cp*T` 守恒。默认配置 `moist=false`，因此该分支不参与标定结果；若要研究水汽反馈，可显式设置 `convection.moist=true`。

---

## 4. 数值方法

### 4.1 气压网格

`grid.PressureGrid` 使用严格几何层厚：

```text
Delta_p(k) = Delta_p(1)*stretch^(k-1)
sum(Delta_p) = ps-ptop
```

层中心取几何平均：

```text
p_center(k) = sqrt(p_lev(k)*p_lev(k+1))
```

### 4.2 时间积分

主求解器采用 **`ode15s` 时间块积分**：

1. 在一个时间块内积分 `dT/dt = radiation.heatingRate(...)`；
2. 每个时间块结束后调用 `convection.adjust`；
3. 由地表能量平衡诊断 `Ts`；
4. 计算 TOA 净通量和温度变化；
5. 满足收敛判据则停止，否则进入下一块。

这样处理是因为顶部气层质量很小，显式大步长容易产生刚性振荡；`ode15s` 对刚性 ODE 更稳健。

初值由 `solver.prepare` 按行星给出 `init_Ts`（地球 288 K、火星 220 K、金星 700 K、泰坦 100 K），构造以该值为地表温度的干绝热剖面，并与等温 `Te` 取较大值。这样可以缩短金星等深大气的升温时间。

默认控制参数：

| 参数 | 地球 | 火星 | 金星 | 泰坦 |
|---|---:|---:|---:|---:|
| `block_days` | 10 | 10 | 365 | 365 |
| `maxBlocks` | 200 | 200 | 250 | 300 |
| `F_tol` | 1e-3 | 1e-3 | 2e-2 | 1e-2 |
| `dT_tol` | 1e-3 | 1e-3 | 1e-3 | 1e-3 |
| `Ts_tol` | 1e-3 | 1e-3 | 1e-3 | 1e-3 |

### 4.3 收敛判据

```text
max|T_new - T_old| < dT_tol
|Ts_new - Ts_old| < Ts_tol
|F_TOA,net| < F_tol
```

其中 `F_TOA,net = F_up(1)-F_down(1) = OLR - Fabs`，平衡目标为 0。

---

## 5. 代码结构

```text
RCE/
├─ main.m                         % 单行星入口
├─ compare.m                      % 多行星/参数组比较
├─ README.md
├─ output/                        % 运行后生成
├─ +config/
│  └─ default_config.m            % 四行星配置、校验、override
├─ +constants/
│  ├─ constant_cauculation.m      % 旧名称（兼容）
│  └─ constant_calculation.m      % 正确拼写包装
├─ +grid/
│  ├─ PressureGrid.m              % 层界/层中心气压
│  └─ height.m                    % 层界/层中心高度
├─ +thermo/
│  ├─ satVaporPressure.m
│  ├─ mixRatio.m
│  ├─ PotentialTem.m
│  ├─ equPotentaiTem.m            % 旧名称（兼容）
│  ├─ equPotentialTem.m           % 正确拼写包装
│  └─ lapseRate.m
├─ +radiation/
│  ├─ planckBand.m                % nb×N 分带 Planck
│  ├─ opticalDepth.m
│  ├─ twoStream.m                 % 长波双流 + 地表反射
│  ├─ shortwave.m                 % 简化短波吸收
│  └─ heatingRate.m
├─ +convection/
│  ├─ d_adjust.m                  % 单次干对流调整
│  └─ adjust.m                    % 干/湿调整总入口
├─ +numerics/
│  ├─ dichotomy.m                 % 带失败处理的二分法
│  └─ adaptStep.m                 % 显式备用步长控制
├─ +solver/
│  ├─ prepare.m                   % 参数组装、初值
│  ├─ solveEquilibrium.m          % RCE 主循环
│  ├─ diagnoseState.m             % 单状态诊断
│  ├─ tendency.m                  % ODE 右端项
│  ├─ surfaceBalance.m            % 地表温度诊断
│  └─ convergence.m               % 收敛判据
├─ +io/
│  ├─ saveResult.m                % .mat/.csv
│  ├─ plotProfile.m               % 单行星剖面图
│  └─ plotComparison.m            % 多行星温度剖面
└─ tests/
   └─ run_tests.m                 % 最小自动化测试
```

### 5.1 数据约定

- 全部使用 SI；
- 索引 1 为大气顶，`N+1` 为地表；气压随索引增大；
- 剖面默认 `1×N` 行向量；层界 `1×(N+1)`；
- 分带量 `nb×N`；`fband` 配置中为 `1×nb`，辐射函数内部统一为列向量；
- `p_lev` 层界，`p_center` 层中心；`T` 层中心温度，`Ts` 地表皮温；
- 配置中 `physical` 的 `g/Rs/Rv/...` 是导出量占位，必须由 `+constants` 重算。

### 5.2 扩展接口

后续若加入更复杂物理，建议保持以下接口：

- `solver.diagnoseState(T,Ts,par,p_lev,p_center)`：所有辐射/热力学诊断集中在此；
- `solver.tendency(T,par,p_lev,p_center)`：ODE 右端项，可替换为更复杂辐射；
- `solver.surfaceBalance(...)`：地表边界，可加入感热/潜热通量；
- `convection.adjust(...)`：对流调整总入口，可替换为更复杂的湿对流；
- `io.saveResult/plotProfile`：输出层。

后续扩展时建议新增：

```text
+solver/surfaceFlux.m       % 感热/潜热通量，替换当前纯辐射地表边界
+thermo/rhProfile.m          % 随高度衰减的相对湿度廓线
+radiation/bandKappa.m       % 分带吸收系数/光谱数据接口
+radiation/shortwaveBand.m   % 分带短波
+io/sweep.m                  % 批量参数扫描与汇总
```

这些文件不需要改动现有求解器的调用顺序，只需在对应接口内替换实现。

---

## 6. 配置与标定

### 6.1 地球默认参数

| 参数 | 值 | 说明 |
|---|---:|---|
| `RH` | 0 | 默认关闭水汽光学，使用均匀混合吸收体 |
| `radiation.kappa` | 0.048 m²/kg | 灰体质量吸收系数 |
| `radiation.q_aborber` | 0.002 kg/kg | 均匀混合背景吸收体 |
| `radiation.sw_fatm` | 0.23 | 大气吸收短波比例 |
| `numerics.block_days` | 10 | 时间块长度 |
| `numerics.maxBlocks` | 200 | 最大时间块数 |

这些参数是通过数值试验标定的**有效参数**，不是从真实光谱数据导出的物理常数。标定目标为：

```text
Ts ≈ 288 K, OLR ≈ 240 W/m², |F_TOA,net| < 1e-3 W/m²
```

当前结果：`Ts=288.37 K`，`OLR=239.88 W/m²`，`F_TOA,net=0.0009 W/m²`。

### 6.2 其他行星

- 火星：`kappa=0.20`、`q_aborber=0.02`、`sw_fatm=0.15`，定性给出 `Ts≈231 K`；
- 金星：`kappa=0.10`、`q_aborber=0.01`、`sw_fatm=0.85`，定性给出 `Ts≈590 K`，低于真实约 737 K；
- 泰坦：`kappa=0.002`、`q_aborber=0.002`、`sw_fatm=0.10`，定性给出 `Ts≈90 K`。

这些值用于验证多行星流程，不应作为真实行星大气结论。

### 6.3 换分辨率/换参数

```matlab
ov = struct( ...
    'grid', struct('N', 60), ...
    'radiation', struct('kappa', 0.05), ...
    'numerics', struct('block_days', 5, 'maxBlocks', 300));
st = main('earth', ov);
```

`default_config` 的 `merge_struct` 会递归覆盖同名结构体字段。

---

## 7. 测试与验收

运行：

```matlab
run('tests/run_tests.m');
```

当前测试覆盖：

1. `PressureGrid` 端点、单调性、几何层厚比；
2. `planckBand` 输出维度与 `sum(B)=sigma*T^4`；
3. `twoStream` 在 `tau=0` 时退化为地表通量；
4. `shortwave` 的 TOA/地表能量分配；
5. `height` 的层中心高度方向；
6. `dichotomy` 正常求根与无根报错；
7. `constant_calculation` 的 `Te/Fabs`；
8. 地球 RCE 收敛、`Ts` 接近 288 K、OLR/TOA 闭合。

建议的进一步验收：

- 干对流调整前后质量加权位温/静力能量守恒；
- `dt`/`block_days` 减半、`N` 加倍时结果稳定；
- 四颗行星均不出现 NaN/Inf；
- 水汽实验（`RH>0`）下检查高层湿度和光学厚度是否合理。

---

## 8. 已知局限与后续工作

### 8.1 当前局限

1. **灰体/少带近似**：默认 `kappa` 为标量，两个辐射带实际上退化；没有真实气体吸收光谱。
2. **地表皮温与最低层空气温度可有较大差异**：默认没有感热/潜热湍流通量，地表能量平衡只包含辐射和短波。
3. **短波是简化参数化**：`sw_fatm` 给定大气吸收比例，没有分带短波、散射和云。
4. **默认干对流**：湿对流代码可用但默认关闭；`mixRatio` 对高层饱和有上限保护，不能替代真实相对湿度剖面。
5. **金星未标定**：`Ts≈590 K`，低于真实值；火星/泰坦仅定性。
6. **无云、气溶胶、大气动力学、季节/日变化**。
7. **`ode15s` 时间块方法**适合求平衡态，不用于短时间尺度瞬变研究。

### 8.2 后续优先级

1. **地表通量**：加入感热/潜热通量，消除皮温与最低层空气的过大差异；
2. **相对湿度剖面**：用随高度衰减的 RH 或观测廓线，替代固定 RH；
3. **分带辐射**：给每个带独立的 `kappa_i`、`q_i`，加入短波分带；
4. **云/气溶胶**：在 `+radiation` 和 `+solver` 接口中增加云光学厚度；
5. **湿对流完善**：用守恒焓/湿静力能量的方案替代当前的相当位温近似；
6. **多行星标定**：为火星、金星、泰坦分别拟合 `kappa/q_aborber/sw_fatm`；
7. **输出与实验管理**：增加批量参数扫描、CSV 汇总、对比图。

---

## 9. 术语与符号

| 符号 | 含义 | 单位 |
|---|---|---|
| `p` | 气压 | Pa |
| `p_lev` | 层界气压 | Pa |
| `p_center` | 层中心气压 | Pa |
| `T` | 温度 | K |
| `Ts` | 地表皮温 | K |
| `theta` | 位温 | K |
| `theta_e` | 相当位温 | K |
| `r` | 质量混合比 | kg/kg |
| `rs` | 饱和混合比 | kg/kg |
| `q` | 吸收体混合比 | kg/kg |
| `tau` | 光学厚度 | 无量纲 |
| `B` | 分带黑体通量 | W/m² |
| `F_up/F_down` | 向上/向下通量 | W/m² |
| `F_abs` | TOA 吸收太阳辐射 | W/m² |
| `Te` | 有效温度 | K |
| `kappa` | 质量吸收系数 | m²/kg |
| `beta` | 双流扩散因子 | 无量纲 |
| `Gamma_d/Gamma_w` | 干/湿直减率 | K/m |

---

## 10. 文档变更

- 2026-11-30：完成求解器、短波、地表平衡、干/湿对流入口、`main/compare/io/tests`；重写 README，补充运行方式、标定参数、结果与局限。
