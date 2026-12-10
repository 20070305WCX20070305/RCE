# 一维辐射—对流平衡模型：理论框架

本文先从连续介质方程建立理论模型，再讨论离散求解。这里的“一维”指全球平均、水平匀一的垂直大气柱；模型不解析纬度差异、环流或天气系统。所得地表温度是理想化单柱的平衡温度，不是完整三维气候模拟结果。

## 1. 状态量与基本假设

取高度 $z$ 向上，重力加速度 $g$ 为常数。空气状态由密度 $\rho$、压强 $p$、温度 $T$ 和垂直速度 $w$ 描述。气体满足理想气体状态方程。长期气候态采用准静力近似。辐射先从局地热力学平衡（LTE）下的吸收—发射方程出发，水汽和对流的处理方式必须明确说明。

CO$_2$ 翻倍实验比较两个平衡态：

$$
x_{\mathrm{CO_2},2}=2x_{\mathrm{CO_2},1}.
$$

两次实验保持太阳常数、行星反照率、总大气质量、地表性质和水汽反馈假设不变。

## 2. 质量守恒、组分守恒与静力平衡

### 2.1 质量守恒

一维连续方程为

$$
\frac{\partial \rho}{\partial t}
+ \frac{\partial (\rho w)}{\partial z}=0.
$$

对任一组分质量混合比 $q_i$，其守恒式为

$$
\frac{\partial (\rho q_i)}{\partial t}
+ \frac{\partial (\rho wq_i+J_i)}{\partial z}=S_i,
$$

其中 $J_i$ 是相对平均流的输送通量，$S_i$ 是源汇。对本作业的 CO$_2$ 实验，可将 CO$_2$ 作为寿命远长于垂直混合时间的给定、均匀混合组分；本模型因此不预测碳循环。

封闭气柱的单位面积总质量满足

$$
m_{\mathrm{col}}=\int_{z_{\mathrm{s}}}^{z_{\mathrm{top}}}\rho\,dz
=\frac{p_{\mathrm{s}}-p_{\mathrm{top}}}{g}.
$$

因此，固定地表气压 $p_{\mathrm{s}}$ 等价于固定柱质量。CO$_2$ 翻倍时可视为以 CO$_2$ 替代等摩尔背景干空气，总压保持不变。

### 2.2 垂直动量与准静力近似

忽略黏性应力时，垂直动量方程为

$$
\rho\frac{Dw}{Dt}=-\frac{\partial p}{\partial z}-\rho g,
\qquad
\frac{D}{Dt}=\frac{\partial}{\partial t}+w\frac{\partial}{\partial z}.
$$

气象大尺度运动中垂直加速度远小于重力，即 $|Dw/Dt|\ll g$。于是得到准静力关系

$$
\frac{\partial p}{\partial z}=-\rho g.
$$

理想气体状态方程写为

$$
p=\rho R_d T_v,
$$

其中 $R_d$ 是干空气比气体常数，$T_v$ 是虚温；干空气近似下 $T_v=T$。含水汽时可使用虚温修正。静力关系使气压适合作为垂直坐标，并给出层质量关系 $\Delta m=\Delta p/g$。

这里的一维动量闭合仅保留垂直静力平衡，不求解水平动量和环流；因此不能称为完整的大气动力学模型。

## 3. 能量守恒

所有能量通量均以向上为正。干空气第一定律可写为

$$
c_p\frac{DT}{Dt}-\frac{1}{\rho}\frac{Dp}{Dt}
=-\frac{1}{\rho}\frac{\partial F_{\mathrm{tot}}}{\partial z},
$$

其中 $c_p$ 是定压比热，$F_{\mathrm{tot}}$ 包括长波、短波以及对流/湍流能量输送。对无平均垂直质量输送的静力单柱，利用 $\partial p/\partial z=-\rho g$，可得压力坐标下的温度方程

$$
c_p\frac{\partial T}{\partial t}
=g\frac{\partial F_{\mathrm{tot}}}{\partial p}.
$$

湿空气需要将潜热输送纳入总焓通量；水汽潜热对应的比焓项为 $L_vq_v$。长期平衡时逐层能量收支为零：

$$
\frac{\partial F_{\mathrm{tot}}}{\partial p}=0,
\qquad
F_{\mathrm{tot}}=F_{\mathrm{LW,net}}+F_{\mathrm{SW,net}}+F_{\mathrm{conv}}.
$$

因此总能量通量随高度为常数。若某层辐射输送无法满足稳定性约束，对流通量 $F_{\mathrm{conv}}$ 重新分配能量；对流调整不能改变整柱总能量。

全球平均吸收太阳辐射为

$$
F_{\mathrm{abs}}=\frac{(1-\alpha_p)S_0}{4},
$$

其中 $S_0$ 是太阳常数，$\alpha_p$ 是行星反照率。长期平衡要求顶层净向上通量为零：

$$
F_{\mathrm{tot,TOA}}=0.
$$

在顶层没有其它短波净通量的条件下，这等价于出射长波等于吸收太阳辐射。地表边界需显式包含吸收短波、向下长波、地表发射/反射以及感热 $H$、潜热 $LE$：

$$
F_{\mathrm{SW,abs,s}}+F_{\mathrm{LW,down,s}}
=F_{\mathrm{LW,up,s}}+H+LE,
$$

$$
F_{\mathrm{LW,up,s}}
=\varepsilon_s\sigma T_s^4+(1-\varepsilon_s)F_{\mathrm{LW,down,s}}.
$$

若首版不研究地表湍流交换，应明确令 $H=LE=0$，而不是把它们隐含在吸收系数中。

## 4. 长波辐射传输与 CO$_2$

令 $I_\nu(z,\mu)$ 为频率 $\nu$、方向余弦 $\mu$ 下的辐射强度，$B_\nu(T)$ 为普朗克函数。令光学厚度 $\tau_\nu$ 从大气顶向下增加，且 $\mu>0$ 表示向上。在 LTE、纯吸收和发射条件下，辐射传输方程为

$$
\mu\frac{\partial I_\nu}{\partial\tau_\nu}
=I_\nu-B_\nu(T),
\qquad
d\tau_\nu=\frac{\kappa_\nu(T,p,\{x_i\})}{g}\,dp.
$$

其中 $\kappa_\nu$ 是依赖频率、温压和气体组成的质量吸收系数。频率 $\nu$ 上的净辐射通量为

$$
F_\nu=2\pi\int_{-1}^{1}\mu I_\nu\,d\mu.
$$

CO$_2$ 通过分子吸收谱改变 $\kappa_\nu$。例如，以分子吸收截面 $\sigma_{\nu,\mathrm{CO_2}}$ 表示时，CO$_2$ 的质量吸收系数可写为

$$
\kappa_{\nu,\mathrm{CO_2}}
=x_{\mathrm{CO_2}}\frac{N_A}{M_{\mathrm{air}}}
\sigma_{\nu,\mathrm{CO_2}}(T,p),
$$

其中 $x_{\mathrm{CO_2}}$ 是摩尔分数，$N_A$ 是阿伏伽德罗常数，$M_{\mathrm{air}}$ 是空气平均摩尔质量。谱线展宽、谱线翼和光学厚度的指数透射效应意味着辐射强迫通常不与 CO$_2$ 浓度成正比。

把频谱合并为 $1$–$3$ 个波带属于数值/物理参数化近似，而非基本定律。每带的吸收或透射参数必须来自谱资料或明确说明的带模型。仅用与 CO$_2$ 无关的灰体参数拟合当前地表温度，不能独立预测 CO$_2$ 翻倍响应。

## 5. 对流稳定性与闭合

干空气位温为

$$
\theta=T\left(\frac{p_0}{p}\right)^{R_d/c_p}.
$$

稳定层结中位温随高度增加，即 $\partial\theta/\partial z>0$。等价地，若环境温度直减率 $\Gamma=-\partial T/\partial z$ 大于干绝热直减率 $\Gamma_d=g/c_p$，则层结不稳定。

含水汽时，在饱和、快速凝结近似下，湿绝热直减率可写为

$$
\Gamma_m=\frac{g}{c_p}
\frac{1+L_vr_s/(R_dT)}
{1+L_v^2r_s/(c_pR_vT^2)},
$$

其中 $r_s$ 是饱和混合比，$R_v$ 是水汽比气体常数。对流调整是满足稳定性约束并守恒柱能量的数值闭合方法，不是额外的基本守恒定律。若使用固定相对湿度，应把它作为明确的水汽反馈假设；它会显著影响 CO$_2$ 翻倍温升。

## 6. 压力坐标离散与松弛迭代

将压力区间划分为若干层，层界压力从大气顶向地表递增。第 $k$ 层质量为

$$
\Delta m_k=
\frac{p_{k+1/2}-p_{k-1/2}}{g}.
$$

对层能量方程积分得到有限体积形式

$$
c_p\Delta m_k\frac{dT_k}{dt}
=F_{\mathrm{tot},k,\mathrm{bottom}}
-F_{\mathrm{tot},k,\mathrm{top}}
\equiv R_k.
$$

平衡解满足所有层的 $R_k=0$，并同时满足顶层能量边界、地表边界和对流稳定性约束。可以仿照泊松方程按残差迭代，但这里的辐射通量依赖整根气柱的温度和光学厚度，不是局地三点差分的泊松算子。

一种伪时间欠松弛更新为

$$
T_k^{(n+1)}=T_k^{(n)}+
\omega\Delta t_*
\frac{R_k^{(n)}}{c_p\Delta m_k},
\qquad 0<\omega\le 1.
$$

其中 $\Delta t_*$ 是数值伪时间，不是天气预报时间。每轮迭代执行：

1. 根据 $T^{(n)}$、气体组成和压力廓线计算各波带光学厚度与上下行辐射通量；
2. 计算各层残差 $R_k$，作欠松弛温度更新；
3. 对超绝热层作守恒的对流调整，并通过地表能量边界更新 $T_s$；
4. 重新计算通量，直到层残差、顶层能量不平衡和温度改变量均足够小。

顶层层质量小，显式更新容易不稳定；出现振荡时应减小 $\Delta t_*$ 或 $\omega$。若收敛较慢，可对残差线性化并使用欠松弛 Newton 更新。对流调整前后应检查整柱能量变化。

先求基准浓度 $x_{\mathrm{CO_2}}$ 的平衡态，再仅将 CO$_2$ 改为 $2x_{\mathrm{CO_2}}$ 并重新求解：

$$
\Delta T_s=T_s(2x_{\mathrm{CO_2}})-T_s(x_{\mathrm{CO_2}}).
$$

至少检查 $\max_k|R_k|$、$|F_{\mathrm{tot,TOA}}|$、$\max_k|T_k^{(n+1)}-T_k^{(n)}|$，以及网格加密后 $\Delta T_s$ 的稳定性。

## 7. 当前仓库与本模型的关系

当前默认算例用固定灰体 $\kappa$ 和背景吸收体拟合地球平衡温度，默认相对湿度为零；CO$_2$ 浓度没有进入光学厚度。因此它可以演示简化 RCE 求解流程，但不能给出有物理依据的 CO$_2$ 翻倍温升。进入计算阶段前，需确定基准 CO$_2$ 浓度、$1$–$3$ 个长波波带的吸收参数来源、水汽廓线、地表湍流边界和对流闭合。经典 Manabe–Wetherald 一维结果约 $2.9\,\mathrm{K}$ 可作量级核对，但不是当前代码的计算结果。
