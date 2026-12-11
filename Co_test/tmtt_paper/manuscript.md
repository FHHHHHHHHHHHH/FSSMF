# 面向 OFDM 同时无线信息与能量传输的非对称异相功放轨迹优化与共享状态模态折叠预失真

**摘要**　为使正交频分复用（OFDM）同时无线信息与能量传输（SWIPT）兼顾合路效率和数字实现开销，本文建立非对称 AB/C Chireix 异相功放的射频—直流前向模型，在给定复输出下辨识低漏极功耗的两路参考驱动。由恒模命令的共、差模状态互补关系构造基态共享模态折叠预失真算子。四抽头 R4 采用 36 个复系数。在 0.4–2.4 W 六档上配平实际平均发射功率。在 2.0 W 时，与拟合等幅参考的同结构 18/14 定点 R4 相比，混合参考 R4 将 DE 从 44.53% 提高到 48.73%，漏极耗电从 4.492 W 降到 4.105 W，子载波 EVM 由 2.66% 变为 3.78%。在相同功率和一半功率分裂下，文献 SSPA 加一维 DPD 和混合 R4 的有效 SINR 分别为 21.03 dB 和 20.30 dB。将比较扩展到布线后的 RFSoC 算术核，从独立并行到共享折叠，DSP 数由 448 降到 228。切换活动估计显示，1 MS/s 时折叠比同样采用共享状态的并行核少耗 43.96% 的动态功耗，737.28 MS/s 时则多耗 49.86%。在 368.64 MS/s 下采用同一时钟和输入节奏时，折叠降低 13.66% 的估计动态功耗。等收能供电分析进一步给出射频端节能能否覆盖可编程逻辑功耗的条件。

**关键词**　Chireix 合路器，数字预失真，异相功率放大器，OFDM，RFSoC，同时无线信息与能量传输。

## I. 引言

正交频分复用（OFDM）同时无线信息与能量传输（SWIPT）面临两个相互关联的设计问题。发射功率放大器需要给高峰均功率比（PAPR）的波形留出峰值裕量，可能因此降低平均漏极效率。接收整流器的射频至直流转换效率则随入射包络分布和工作区间变化。二极管小信号展开中的四阶项可解释部分高峰值激励的收能优势，实际整流器还受饱和、匹配和负载限制 [1]、[2]、[12]。联合比较时需要给出波形、参考面和实际发射与接收功率。

Fernández 等在单路固态功放（SSPA）前引入压扩和数字预失真（DPD），以在允许的失真条件下减小输入回退 [1]。接收端的扩展操作会改变噪声统计。另一条途径是用两路幅相可控的功放合成目标射频包络。Zeng 等用非对称支路和改进 Chireix 合路器，在 2.58 GHz 器件上实测了扩展回退区的漏极效率 [3]。双路驱动对同一个复输出有多种实现，本文用这一冗余自由度重新分配支路幅相和漏极供电，同时保留原 OFDM 目标。

宽带 DPD 的实际开销与定点位宽、样本并行度、数据活动和时钟频率有关 [4]–[8]。多控制量联合优化和变包络异相也已在供电调制或发射机线性化中得到研究 [9]、[10]。本文利用异相分离后的双路恒模命令所满足的共、差模状态互补关系，在同一个模型结构中同时共享状态和复用模态算术。

![图 1. 压扩与非对称异相发射机。](figures/fig01_swipt_architecture.png)

**图 1.** 两种 SWIPT 发射和接收结构。（a）文献 [1] 的单路压扩、预失真与接收扩展流程。（b）采用共享状态预失真的双路非对称异相结构。SCS 表示信号分量分离，$\rho$ 为分配给整流器的接收功率比例。[矢量图](figures/fig01_swipt_architecture.pdf)

本文的主要工作有四项。第一，建立共同描述两路驱动、复射频输出与漏极供电的前向模型，并明确连续漏压和求解残差约束。第二，为给定 OFDM 目标辨识低漏极功耗的连续驱动轨迹，用逐点多起点寻优审查该轨迹的功耗代价。第三，推导共享模态状态，拟合含 36 个复系数的 R4 预失真算子，并通过四组布线后 RTL 核分别验证状态共享和时隙折叠。第四，先在同一个 OPA 中隔离驱动轨迹与定点拟合的影响，再引入文献 [1] 的独立 SSPA 基线，比较多个实际等发射功率点上的通信、收能和供电条件。

## II. 非对称 OPA 与 SWIPT 前向模型

### A. 功率分裂、压扩和有效 SINR

令 $y[n]$ 为 PA 输出复包络，单位为 $\sqrt{\mathrm W}$，因此平均发射射频功率为 $P_{\mathrm{RF,Tx}}=\mathbb E|y|^2$。设信道功率增益为 $G$，接收端用理想功率分裂器将 $\rho$ 比例的射频功率送入整流器。信息支路的均衡前样本为 $r[n]=\sqrt{G(1-\rho)}\,y[n]+v[n]$，$v[n]$ 为分裂后添加的接收机噪声。

对径向压缩映射 $C(ae^{j\phi})=f(a)e^{j\phi}$，其逆映射对径向、切向小扰动的幅度增益分别为 $1/f'(a)$ 和 $a/f(a)$。逆映射输入处的圆对称小噪声经过扩展后的条件功率增益为

$$
 \upsilon(a)=\tfrac12\left(\frac{1}{f'(a)^2}+\frac{a^2}{f(a)^2}\right). \tag{1}
$$

对于 $f(a)=A\log(1+\mu a/A)/\log(1+\mu)$，两项幅度增益在 $a\to0$ 时均趋于 $\log(1+\mu)/\mu$。在发射平均功率相同的条件下，式（1）的平均值还需乘以压缩后与压缩前的包络均方比。对本研究的三条 OFDM 记录和 $\mu=1.25$，该一阶实验得到相对噪声倍率 1.095、1.077 和 1.049。免压扩结构移除了这一扩展操作，实际 SINR 仍取决于接收功率、PA 失真和均衡误差。[局部噪声倍率数据](data/system_noise_jacobian.csv)

对接收有效子载波 $z$ 及原始 QPSK 序列 $s$，用 $g=(s^{\mathrm H}z)/(s^{\mathrm H}s)$ 做复增益校正，令 $e=z-gs$，则 $s^{\mathrm H}e=0$。本文以 $|g|^2\|s\|_2^2/\|e\|_2^2$ 定义经验有效 SINR，在无噪声条件下由同一投影定义子载波 EVM。该有限记录投影与高斯特定条件下的 Bussgang 分解具有相近的增益—残差形式 [11]。六种方案的排序由各自在同一接收条件下的实际输出和误差决定。

### B. 非对称 AB/C 器件模型

两路归一化驱动为 $w_i=|w_i|e^{j\phi_i}$。标称输入映射为 $P_{\mathrm{in},i}=1~\mathrm W\,(|w_i|/w_{\mathrm{ref}})^2$，其中 $w_{\mathrm{ref}}=1/\sqrt 2$。支路截断余弦电流及经验热降额跨导为

$$
 i_{0,i}(\theta)=g_i(h_i)[b_i+\kappa_i |w_i|\cos(\theta+\phi_i)]_+,\qquad
 g_i(h_i)=\frac{g_{m,i}}{1+\beta_i h_i/P_{\mathrm{ref}}}. \tag{2}
$$

主、辅路的过驱偏置为 $b_1=+0.1$ V、$b_2=-4.2$ V，驱动比例为 $\kappa_1=16.0$ V、$\kappa_2=24.295$ V，静态跨导为 $g_{m,1}=0.235$ S、$g_{m,2}=0.245$ S，漏极电源为 $V_{\mathrm{DD}}=28$ V。热模型采用 $\beta_i=0.06$、$P_{\mathrm{ref}}=25$ W。令 $a_i=\kappa_i|w_i|>0$，导通半角为 $\alpha_i=\cos^{-1}[\operatorname{clip}(-b_i/a_i,-1,1)]$。进入膝点修正前的周期平均电流为 $g_i(h_i)(b_i\alpha_i+a_i\sin\alpha_i)/\pi$。零驱动下 AB 主路仍消耗约 0.658 W。C 类辅路在 $a_2>4.2$ V 后开始导通，对应归一化驱动 $|w_2|>0.17288$ 或端口射频功率 59.77 mW。

### C. Chireix 负载调制及射频—直流联合求解

将无源三端口合路器的导纳按两路输入和一路输出分块：

$$
 \begin{bmatrix}J\\-Y_Lv_o\end{bmatrix}
 =\begin{bmatrix}Y_{bb}&Y_{bo}\\Y_{ob}&Y_{oo}\end{bmatrix}
  \begin{bmatrix}v_b\\v_o\end{bmatrix},\qquad
 Y_{\mathrm{red}}=Y_{bb}-Y_{bo}(Y_{oo}+Y_L)^{-1}Y_{ob}. \tag{3}
$$

其中 $Y_{bb}=\operatorname{diag}(G_\ell+jB_1,G_\ell+jB_2)$，$Y_{bo}=Y_{ob}^{\mathsf T}=-j[Y_{01},Y_{02}]^{\mathsf T}$，$Y_{oo}=2G_\ell$。本模型取 $G_\ell=0.5$ mS、$Y_{01}=Y_{02}=21.8$ mS、$Y_L=1/(50~\Omega)$、$B_2=-25$ mS。$B_1$ 使得 $J_2=0$ 时主路等效输入导纳的虚部为零，此时载频处实阻为 77.408 $\Omega$。三端口耗散二次型的特征值为 0.5、0.5 和 1.0 mS。

支路基波峰值电压为 $v_{b,i}$。取 $V_{k,1}=3.0$ V、$V_{k,2}=3.2$ V 的连续膝点因子，从同一周期电流提取基波和直流：

$$
 \begin{aligned}
 i_{d,i}(\theta)&=i_{0,i}(\theta)\tanh\!\left(\frac{V_{\mathrm{DD}}+\operatorname{Re}\{v_{b,i}e^{j\theta}\}}{V_{k,i}}\right),\\
 J_i(v_b)&=-2\langle i_{d,i}(\theta)e^{-j\theta}\rangle_\theta,\quad
 I_{\mathrm{DC},i}=\langle i_{d,i}\rangle_\theta,\\
 F(v_b)&=Y_{\mathrm{red}}v_b-J(v_b)=0 .
 \end{aligned} \tag{4}
$$

用 128 个载波相位采样进行积分，并用阻尼迭代求解式（4）。端口复包络为 $v_o=-(Y_{oo}+Y_L)^{-1}Y_{ob}v_b$、$y=v_o/\sqrt{2R_L}$，漏极供电为 $P_{\mathrm{DC}}=V_{\mathrm{DD}}\sum_i I_{\mathrm{DC},i}$。物理有效性检查包括 $V_{\mathrm{DD}}-|v_{b,i}|$ 的连续最小值、非负器件耗散、无源网络的功率平衡和电流残差。参考寻优限制每支路输入不超过 1 W，并保留至少 0.45 V 漏压裕量。两路各输入 1 W 时，差相 $+40^\circ$ 给出 27.892 W 输出及 65.03% 漏极效率。差相 $-40^\circ$ 时数值解的最小漏压为 −3.143 V，超出有效工作域。批量计算在 105 个工作点的输出功率相对原标量求解器最大差为 $5.19\times10^{-12}$ W。[求解与能量审计](../model_audit.md)

![图 2. OPA 前向模型、支路导通和输出回退特性。](figures/fig02_forward_model.png)

**图 2.** （a）射频—直流耦合求解及慢状态反馈。（b）随归一化支路驱动变化的导通半角和理想直流电流。（c）以 20 W 为公共输出回退参考的漏极效率。辅路关闭曲线用于解释同一 OPA 的工作机理。[矢量图](figures/fig02_forward_model.pdf) · [导通与回退数据](rf_evidence.md)

### D. 慢热状态和能量效率

支路耗散为 $P_{\mathrm{diss},i}=V_{\mathrm{DD}}I_{\mathrm{DC},i}-\tfrac12\operatorname{Re}(v_{b,i}J_i^*)$，可用单极点模型描述状态记忆：

$$
 h_i[n+1]=\lambda_i h_i[n]+(1-\lambda_i)P_{\mathrm{diss},i}[n],\qquad
 \lambda_i=\exp(-T_s/\tau_i). \tag{5}
$$

主结果采用冷态 $h_i=0$。另用相同定点驱动求解 $h_i=\mathbb E P_{\mathrm{diss},i}$ 作为慢热稳态敏感性。三条混合 R4 记录中的平均射频输出降低 0.356%–0.406%，DE 降低 0.048–0.060 个百分点。实验依赖给定的热跨导系数。实际热时间常数、宽带匹配和电气记忆需器件标定。[慢热稳态数据](data/rf_thermal_slow_state.csv)

按时间平均功率定义：

$$
 \begin{aligned}
 \eta_{\mathrm{PA}}&=\overline P_{\mathrm{RF,Tx}}/\overline P_{\mathrm{DC}},&
 \mathrm{PAE}&=(\overline P_{\mathrm{RF,Tx}}-\overline P_{\mathrm{in}})/\overline P_{\mathrm{DC}},\\
 \eta_{\mathrm{EH}}&=\overline P_{\mathrm{DC,Rx}}/(\rho G\overline P_{\mathrm{RF,Tx}}),&
 \eta_{\mathrm{PA\text{-}limited}}&=\rho G\eta_{\mathrm{PA}}\eta_{\mathrm{EH}},\\
 \eta_{\mathrm{supply}}&=\frac{\overline P_{\mathrm{DC,Rx}}}
  {\overline P_{\mathrm{DC}}+\overline P_{\mathrm{in}}/\eta_{\mathrm{drv}}
   +P_{\mathrm{core,dyn}}+P_{\mathrm{common}}}.
 \end{aligned} \tag{6}
$$

$\overline P_{\mathrm{in}}$ 为合计入射射频功率，$P_{\mathrm{core,dyn}}$ 为数字核的增量动态功耗。整流器采用根据 [1] 中 915 MHz SMS7630 例子建立的静态转换效率曲线，逐样点施加到接收包络功率上再取均值。仿真采用平坦信道与理想分裂器，整流器动态储能未加入模型。式（6）区分 PA×EH 乘积、含传播/分裂的直流效率以及计入增量数字功耗的供电账本。

### E. 文献 SSPA 基线及功率口径

文献 [1] 式（5）采用无记忆 SSPA，令输入 $u$ 为相对于渐近饱和尺度的无量纲复驱动，则物理输出包络取

$$
 y_{\mathrm{SSPA}}=\sqrt{P_{\mathrm{sat}}}\,
          \frac{u}{(1+|u|^{\,2p})^{1/(2p)}},\qquad p=1.2 .
$$

AM/PM 取零。文献仿真用归一化饱和幅度 $A_s=1$。本研究用 OPA 的 20 W 命令参考给 SSPA 设定 $P_{\mathrm{sat}}=20$ W，只确定共同的输出功率尺度。根据 [1] 的阶数与训练框架，用 4 阶多项式辨识 PA 幅度曲线，并以 7 阶零截距多项式拟合式（5）的反向样本。7 阶预失真拟合在归一化目标幅度 $[0,0.985]$ 的 4,097 个样点上进行。为使训练误差对应 PA 输出偏差，反向残差按式（5）幅度响应的局部导数加权。这是本文的数值适配，另保留普通最小二乘的敏感性数据。在线只运行冻结的一维多项式，PA 前向运算采用原式（5）。两种 SSPA 数字预失真方案共用同一拟合。压扩方案取文献 $\mu=1.25$。原文用等 EVM 选 IBO 缩减量，本实验改用相同实发平均功率，避免将回退变化混入等输出比较。

式（5）未给出器件的漏极电流或物理射频输入增益。按 [1] 式（4）的常流 Class-A 理想假设和 50% 饱和效率，推算的固定直流代理为 $P_{\mathrm{DC,A}}=P_{\mathrm{sat}}/0.5=40$ W，在 2.0 W 平均输出时对应 5.00% 漏极效率。将 SSPA 的此类结果标注为条件推算，表中的实端口 PAE 留空。已发表效率数值只在表 VI 中连同原文条件列示。[文献方程与复现口径](fernandez_model.md) · [基线源代码](scripts/fernandez_pa.py)

## III. 基态共享算子与参考驱动轨迹

![图 3. 离线参考轨迹选择与等输出直流功率等高线。](figures/fig03_trajectory.png)

**图 3.** （a）从等输出参考到拟合与实时候选驱动。（b）、（c）分别固定两路差相 $+40^\circ$ 和 $+107.484^\circ$ 的漏极直流和射频输出等高线。两个标记点均输出 8 W，灰区为出界工作点。[矢量图](figures/fig03_trajectory.pdf) · [等高线数据](data/rf_contour_maps.npz)

### A. 共、差模命令状态的互补关系

对 $|x[n]|\le1$，异相信号分量分离生成两路半径均为 $1/2$ 的命令：

$$
 u_{1,2}[n]=\tfrac12\exp(j[\arg x[n]\pm\arccos|x[n]|]),\qquad
 c=(u_1+u_2)/2,\quad d=(u_1-u_2)/2. \tag{7}
$$

于是 $x=u_1+u_2$。定义 $q_c=4|c|^2$ 和 $q_d=4|d|^2$，有 $q_c+q_d=2(|u_1|^2+|u_2|^2)=1$。差模的状态幂可展开在同一个 $q_c$ 上：

$$
 q_d^k=(1-q_c)^k=\sum_{j=0}^k(-1)^j\binom{k}{j}q_c^j . \tag{8}
$$

对以次数升序排列的列系数向量，$P_{jk}=(-1)^j\binom{k}{j}$（$j\le k$）构成三角变换，其余元素为零。连续两次代入即回到原变量，因而 $P^2=I$。这样，共、差模可以共享状态生成和延时历史。该互补关系适用于预失真前的恒模命令，预失真后的两路功放驱动可同时变幅和变相。

### B. R4 结构与有符号仿射坐标

令 $r_c=c$、$r_d=d$、$q=q_c$，两个模态输出为

$$
 z_m[n]=\sum_{\ell=0}^{3}r_m[n-\ell]\sum_{k=0}^{3}a_{m,\ell,k}q[n-\ell]^k+
 r_{\bar m}[n]\big(b_{m,0}+b_{m,3}q[n]^3\big),\qquad m\in\{c,d\}. \tag{9}
$$

由 $w_1=z_c+z_d$、$w_2=z_c-z_d$ 重构两路复驱动。R4 含 32 个主对角项和 4 个跨模态项。主路径的 4 个抽头共享状态历史，分别按 Horner 结构求值。现有 RTL 使用 $q_c\in[0,1]$。

![图 4. 共享状态生成、求值和逆蝶形重构。](figures/fig04_shared_state_operator.png)

**图 4.** 使用 $q_c$ 的 R4 数据流。模态系数选择后进入统一的主路径和跨模态算术，输出再按共、差模重构。[矢量图](figures/fig04_shared_state_operator.pdf)

对于 $q=\alpha+\beta\xi$，主路径系数可精确重算为 $a'_j=\sum_{k=j}^{K}\binom{k}{j}\alpha^{k-j}\beta^j a_k$。跨模态项需保留 $q^3$ 或其在 $\xi$ 中的完整展开，用 $\xi^3$ 直接替换会改变稀疏模型空间。用冻结的 8,192 个训练样点测试 $\xi=2q-1$。对三次基，列 RMS 归一化后的共模条件数从 263.7 降至 31.3，差模从 97.7 升至 105.9，最大系数分量从 5.924 降至 0.850，浮点驱动的最大差值小于 $2\times10^{-15}$。18/14 位逐级整数软件回放的最大差值为 8 个 I/Q LSB，输出 NMSE 中位数退化约 0.007 dB。坐标调节的系数范围、矩阵条件数和实际定点误差需分别报告。[条件数](data/operator_conditioning.csv) · [整数回放](data/operator_affine_integer.csv)

![图 5. 状态基条件数与参考模型复杂度。](figures/fig05_operator_conditioning.png)

**图 5.** （a）、（b）两种表征下的单项式 RMS 和经列 RMS 归一化的设计矩阵条件数。（c）、（d）历史行为模型中随参数规模变化的 NMSE 和 ACPR，标记为三个留出记录的中位数，误差棒给出范围。[矢量图](figures/fig05_operator_conditioning.pdf)

### C. 等输出轨迹寻优与监督拟合

令目标 $s[n]=\sqrt{P_0}x[n]$，$P_0=20$ W。参考驱动由如下约束问题得到：

$$
 \begin{aligned}
 &\min_{w_1,w_2}\ P_{\mathrm{DC}}(w_1,w_2;h)
        +\nu[P_{\mathrm{in},1}(w_1)+P_{\mathrm{in},2}(w_2)]\\
 &\text{subject to}\quad y(w_1,w_2;h)=s[n],\
 P_{\mathrm{in},i}\le1~\mathrm W,\quad V_{\mathrm{DD}}-|v_{b,i}|\ge0.45~\mathrm V .
 \end{aligned} \tag{10}
$$

$\nu=0$ 对应只计漏极功耗，$\nu=1/\eta_{\mathrm{drv}}$ 包含驱动级供电。在正则工作点，复输出等式对四个实驱动坐标施加两个实约束。可先对两路幅度和有符号差相搜索等功率解，再通过公共相位将合成输出对准 $s[n]$。

对 0.3–20 W 的十个功率点进行多起点约束优化并保留经标量模型复核的最佳可行候选。以 8 W 为例，等幅 $+40^\circ$ 点需 17.054 W 漏极直流，多起点搜索的最低漏极功耗候选位于 $+107.484^\circ$，耗电 12.606 W，连续最小漏压为 0.452 V。为了可连续生成拟合标签，另在校准记录上筛选连续驱动律。360 条候选中有 74 条覆盖完整目标范围。按平均漏极功耗选择的相对幅度为 $0.85t$、$t^{1.6}$，差相为 $130^\circ-70^\circ t$。在给定驱动效率下此律也被含驱动供电目标选中。20 W 处逐点最佳候选比连续律少用 0.3155 W 漏极直流。[连续驱动律](../results/drive_law_search.csv) · [逐点可行解](../results/pointwise_reference.csv)

将连续驱动律按幅度反查并补偿公共相位，得到需监督拟合的两路参考。两路的和、差各除以 2，分别作为共模和差模目标。在式（9）的设计矩阵上做列 RMS 归一化，用 SVD 岭回归辨识系数。校准、系数拟合、正则化选择和最终测试使用不同数据。等幅参考和混合参考均采用相同的 R4 结构与 18/14 位格式，最终算子保持冻结。

### D. 固定算子的分式工作点选择

令 $H(a)=P_{\mathrm{DC,Rx}}(a)$，$D(a)=\overline P_{\mathrm{DC}}(a)+\overline P_{\mathrm{in}}(a)/\eta_{\mathrm{drv}}$，其中 $a$ 为混合 R4 的 OFDM 命令电平。对满足约束的离散候选，从 $\lambda_0=0$ 开始，选 $a_k\in\arg\max[H(a)-\lambda_kD(a)]$ 并迭代 $\lambda_{k+1}=H(a_k)/D(a_k)$ [13]。通过全枚举复核最优比值，并用留出记录评估所选电平。该步骤用于固定系数下的工作点选择。

## IV. RFSoC 流式硬件架构

R4 算术核接收两路 Q1.15 复数指令流，每拍承载两路各四个连续样点。状态流水线执行共模（CM）和差模（DM）蝶形变换，将共享状态 $q_c=4|u_c|^2$ 量化为 Q2.16，并在接收有效数据拍时推进历史样点。当前样点和前三个样点构成四个抽头。硬件直接使用未中心化的状态 $q_c$ 和 Q4.14 系数。Horner 求值的中间量采用 18 位有符号数，模态求和采用 32 位有符号累加器。表 II 的逐级整数实验还考查了动态范围更宽的 18/12 格式。表 III 的布线后实现采用 18/14 格式。

每个模态引擎处理一路并行通道，计算四个三次主多项式和两个可编程跨模态项。折叠结构先将共模操作数送入四个引擎，暂存对应的数据和状态，下一周期再送入差模操作数。系数库标签随数据拍传递，模态选择信号决定系数及跨模态项的读取地址。共模结果暂存至差模结果到达，随后按 $w_1=z_c+z_d$、$w_2=z_c-z_d$ 重构两支路并饱和量化为 Q1.15。有效与就绪（valid/ready）握手产生背压时，暂停流水线推进。图 6 展示状态流水线之后的模态分发顺序，整个算术核使用同一时钟。

A–D 四种结构分别切换状态共享和调度方式。A、D 独立计算差模主状态，跨模态项均使用 $q_c$。并行结构在 184.32 MHz 下运行八个模态引擎，启动间隔为一周期。折叠结构在 368.64 MHz 下复用四个引擎，启动间隔为两周期。两种调度方式的标称吞吐率均为每秒 737.28 百万对双支路复数样点。每个模态引擎映射至 52 个 DSP48E2 单元。由 A 改为 C，共享状态前端节省 12 个 DSP，折叠节省 208 个，共减少 220 个，较 A 的 448 个减少 49.11%。在同样采用共享状态时，折叠核 C 比并行核 B 少用 47.71% 的 DSP。

![图 6. 四通道并行流式算术与模态调度](figures/fig06_streaming_rtl.png)

**图 6.** 采用四通道模态引擎阵列和单个共享状态流的 R4 流式架构。（a）状态生成、操作数选择、系数库及支路重构通路。（b）368.64 MHz 下状态流水线之后的模态分发顺序。[矢量 PDF](figures/fig06_streaming_rtl.pdf)

## V. 实验与仿真结果

### A. 模型复杂度、数值条件与运算精度

**表 I. 模型复杂度与线性化精度。**

表中各指标均为三条独立留出记录的中位数。既有公共 SCS 实验采用含耗散记忆效应的 2.58 GHz 负载调制 PA 行为模型，目标峰值固定为 10 W，激励为以 737.28 MS/s 采样的 20 MHz 周期性 64-QAM 多载波信号。其邻道功率比（ACPR）由单周期 FFT 分别积分两侧 20 MHz 邻道所得，并取其中较差的一侧。本文冷态 OPA 实验采用三条 4096 样点的 QPSK-OFDM 记录，目标满量程定义为 20 W，采样率为 737.28 MS/s。其较差侧 ACPR 由连续分窗的 Welch 谱估计获得，邻道积分带宽为 20.88 MHz。两组的 PA 模型、参考驱动分配、波形设置与 ACPR 计算方法各有不同，输出 NMSE 均按各自实验规定的固定复数目标计算。

| 实验方案 | 模型 | 有效复系数数目 | 输出 NMSE（dB） | 较差侧 ACPR（dBc） |
|---|---|---:|---:|---:|
| 既有公共 SCS | 固定校准 | 0 | −13.929 | −26.100 |
| 既有公共 SCS | 完整 $2\times2$ FIR，单抽头 | 4 | −17.109 | −24.439 |
| 既有公共 SCS | R0 | 32 | −8.416 | −14.115 |
| 既有公共 SCS | R2 | 34 | −28.585 | −36.248 |
| 既有公共 SCS | R4 | 36 | **−28.669** | **−36.251** |
| 既有公共 SCS | R6 容量限制，保留四个跨模态项 | 36 | −28.669 | −36.251 |
| 既有公共 SCS | 完整 CM/DM | 64 | −28.683 | −36.306 |
| 既有公共 SCS | 交叉记忆模型 | 112 | −29.226 | −36.461 |
| 本文冷态 OPA | 未校正的等幅驱动 | 0 | −7.152 | −17.544 |
| 本文冷态 OPA | 完整 $2\times2$ FIR，单抽头 | 4 | −16.334 | −18.631 |
| 本文冷态 OPA | 单抽头 R4 字典 | 12 | −24.839 | −20.007 |
| 本文冷态 OPA | R0 | 32 | −22.118 | −19.516 |
| 本文冷态 OPA | R2 | 34 | −22.463 | −19.704 |
| 本文冷态 OPA | R4 | 36 | **−24.776** | **−20.011** |
| 本文冷态 OPA | 完整 CM/DM | 64 | −27.163 | −20.139 |

在既有公共 SCS 实验中，R4 所用复系数比完整 CM/DM 少 43.75%，其输出 NMSE 仅高 0.014 dB。相较于包含跨模态线性项的完整 FIR，R0 字典少了这一基函数。R2 恢复跨模态线性项，R4 再引入三次跨模态项。依既有验证准则，R6 容量限制下选出的仍为相同的四个有效跨模态项。冷态 OPA 实验中，R4 与完整 CM/DM 的输出 NMSE 相差 2.387 dB。在该准静态模型下，单抽头 R4 的精度与四抽头 R4 接近。这些结果支持用 R4 折中精度与复杂度，具体可达到的精度取决于 PA 和参考轨迹。[含最小值与最大值的数据表](data/operator_model_comparison.csv) · [既有实验原始对照](../../1015/conditioning/input_snapshot/experiment2/comparison.json) · [本文测试指标](../results/test_metrics.csv)

**表 II. R4 逐级定点运算结果。**

格式栏列出系数的总位数和小数位数。18/12 格式的有符号系数和 Horner 增益范围为 $[-32,32-2^{-12}]$，18/14 的对应范围为 $[-8,8-2^{-14}]$。使用原始状态时，既有公共 SCS 拟合的系数实部或虚部的绝对值最大为 27.943942，72 个分量中有 18 个超出 18/14 的范围。该组 18/12 和 20/14 的结果来自逐级整数仿真。既有 CW 组采用连续波零陷校准点构建逆参考，辨识出独立一组系数，仍沿用相同的宽带 PA 行为模型测试波形。本文冷态 OPA 的 18/14 拟合系数装入硬件系数库，在 B/C 两核上另外完成 RTL 回放。下表列出经软件 PA 模型评估所得的三条记录结果。[精度数据与计数](data/operator_fixed_precision.csv) · [既有整数运算记录](../../1015/conditioning/integer_bridge_results.json) · [本文逐种子计数](../results/fixed_point.csv)

| 实验方案 | 格式（总位数/小数位数） | 浮点 NMSE（dB） | 定点 NMSE（dB） | 定点与浮点之差（dB） | Horner / 跨模态特征 / 累加器 / 输出饱和或溢出次数 |
|---|---:|---:|---:|---:|---:|
| 既有公共 SCS | 18/12 | −28.669 | −28.559 | +0.110 | 0 / 0 / 0 / 0 |
| 既有公共 SCS | 20/14 | −28.669 | −28.566 | +0.103 | 0 / 0 / 0 / 0 |
| 既有 CW 校准 | 18/14 | −22.876 | −22.889 | −0.013 | 0 / 0 / 0 / 0 |
| 本文冷态 OPA | 12/8 | −24.776 | −23.867 | +0.909 | 0 / 0 / 0 / 0 |
| 本文冷态 OPA | 14/10 | −24.776 | −24.515 | +0.262 | 0 / 0 / 0 / 0 |
| 本文冷态 OPA | 18/12 | −24.776 | −24.731 | +0.045 | 0 / 0 / 0 / 0 |
| 本文冷态 OPA | 18/14 | −24.776 | −24.776 | +0.001 | 0 / 0 / 0 / 0 |
| 本文冷态 OPA | 20/14 | −24.776 | −24.776 | +0.001 | 0 / 0 / 0 / 0 |

既有 CW 组的整数运算记录另有一次状态上限钳位，独立于表 II 的饱和和溢出事件统计。对本文记录的逐级软件对照中，采用共享状态的 B 与 C 逐字一致，采用独立状态的 A 与 D 也逐字一致。$q_d$ 与 $q_c$ 之间的代数转换在实数运算下精确等价。输入和状态经量化后，两种状态表示可能产生不同的输出字。[定点输出等价性与精度计数](../results/fixed_point.csv) · [布线后回放证据](../results/hardware_current.json)

### B. 硬件消融与基于切换活动的功耗估计

**表 III. 737.28 MS/s 下四种 R4 核的布线后资源与功能等价性。**

| 核 | 主状态 | 调度 | 时钟（MHz） | 启动间隔（周期） | 状态前端 / 模态引擎 DSP | DSP48E2 总数 | LUT | FF | WNS（ns） | RTL 逐字一致的配对核 | PA 输出 NMSE（dB） |
|:--:|:--|:--|--:|--:|--:|--:|--:|--:|--:|:--:|--:|
| A | 独立 | 并行 | 184.32 | 1 | 32 / 416 | 448 | 13,769 | 11,086 | +0.733 | D | −22.8858 |
| B | 共享 | 并行 | 184.32 | 1 | 20 / 416 | 436 | 13,654 | 10,890 | +0.578 | C | −22.8889 |
| C | 共享 | 折叠 | 368.64 | 2 | 20 / 208 | 228 | 8,703 | 9,872 | +0.151 | B | −22.8889 |
| D | 独立 | 折叠 | 368.64 | 2 | 32 / 208 | 240 | 8,853 | 10,496 | +0.088 | A | −22.8858 |

四种算术核均在 Vivado 2020.2 中独立于顶层（out of context，OOC）实现，目标器件为 ZCU111 所用的 xczu28dr-ffvg1517-2-e RFSoC。内部路径采用 0.10 ns 的时钟不确定度，外部 I/O 未设置时延约束。对每种状态表示，折叠核与相应的并行核在三条既有回放记录上逐字一致，每条包含 4096 对双支路样点。在这组历史测试中，共享状态核与独立状态核之间的输出最大相差 10 个 Q1.15 LSB。表中 NMSE 为既有 CW 校准 PA 模型实验的中位数。当前物理模型辨识得到的系数沿用相同硬件接口，在表 IV 的回放中另行验证。[资源数据](data/hardware_resources.csv) · [既有实验核对](../hardware_notes.md)

**功耗估计方法**

表 IV 分列无活动矢量的 OOC 基准估计和基于工作负载的 RTL 切换活动交换格式（switching activity interchange format，SAIF）估计。后者将冻结的 R4 系数和一条留出 OFDM 记录用于 RTL 回放，对照定点参考模型逐字核验 2176 对复数样点，预热 128 对后捕获 2048 对的切换活动。三档有效吞吐率的配对比较均使用相同的输入样点和系数配置。1 MS/s 下两核均工作于 100 MHz，每 400 周期接收一个四样点对数据拍。368.64 MS/s 和 737.28 MS/s 两档中，B、C 的时钟分别为 184.32 MHz 和 368.64 MHz。中间档 B 每两周期接收一拍，C 每四周期接收一拍。全速档 B 每周期接收一拍，C 每两周期接收一拍。

**表 IV. 匹配有效吞吐率时的布线后功耗估计。**

| 活动来源 | 吞吐率（MS/s） | 核 | 时钟（MHz） | 输入拍间隔（周期） | 时钟 / CLB / 互连 / DSP（W） | 动态功耗（W） | 器件静态功耗（W） | 单对样点动态能量（nJ） |
|:--|--:|:--:|--:|--:|:--|--:|--:|--:|
| 无活动矢量 | 737.28 | A | 184.32 | 1 | 0.091 / 0.197 / 0.296 / 0.553 | 1.137 | 1.095 | 1.542 |
| 无活动矢量 | 737.28 | B | 184.32 | 1 | 0.088 / 0.194 / 0.291 / 0.535 | 1.108 | 1.094 | 1.503 |
| 无活动矢量 | 737.28 | C | 368.64 | 2 | 0.150 / 0.313 / 0.486 / 0.686 | 1.635 | 1.099 | 2.218 |
| 无活动矢量 | 737.28 | D | 368.64 | 2 | 0.160 / 0.321 / 0.512 / 0.708 | 1.701 | 1.100 | 2.307 |
| RTL SAIF | 1.00 | B | 100.00 | 400 | 0.052 / 0.055 / 0.081 / 0.201 | 0.389 | 1.088 | 389.0 |
| RTL SAIF | 1.00 | C | 100.00 | 400 | 0.040 / 0.026 / 0.047 / 0.105 | 0.218 | 1.086 | 218.0 |
| RTL SAIF | 368.64 | B | 184.32 | 2 | 0.099 / 0.165 / 0.234 / 0.440 | 0.937 | 1.093 | 2.542 |
| RTL SAIF | 368.64 | C | 368.64 | 4 | 0.154 / 0.254 / 0.360 / 0.528 | 1.295 | 1.096 | 3.513 |
| RTL SAIF | 368.64 | C* | 184.32 | 2 | 0.079 / 0.177 / 0.245 / 0.308 | 0.809 | 1.092 | 2.195 |
| RTL SAIF | 737.28 | B | 184.32 | 1 | 0.101 / 0.202 / 0.281 / 0.495 | 1.079 | 1.094 | 1.463 |
| RTL SAIF | 737.28 | C | 368.64 | 2 | 0.159 / 0.353 / 0.489 / 0.616 | 1.617 | 1.099 | 2.193 |

Vivado 报告按毫瓦舍入，分项之和可能和报告总量相差 1 mW。B、C 的网表网络中可直接匹配 SAIF 活动的比例分别为 8.42% 和 12.15%，功耗估计的置信度为中等（Medium），其余网络的活动由工具传播或估算。将同一时刻两支路各一个复数样点计为一对，单对样点的动态能量等于动态功耗除以有效样点对速率。1 MS/s 下，C 的动态功耗估计比 B 低 43.96%。采用上述倍频调度时，在 368.64 和 737.28 MS/s 下，C 分别比 B 高 38.21% 和 49.86%。在全速档，B 到 C 增加的 0.538 W 中，最大两项为互连（0.208 W）和 CLB 逻辑（0.151 W）。C* 对照让 C 在与 B 相同的 184.32 MHz 时钟和输入节拍下回放同一激励，有效吞吐率同为 368.64 MS/s。C* 的 RTL 输出仍逐字一致，动态功耗估计为 0.809 W，比 B 低 13.66%，内部最差建立时序裕量（WNS）为 +2.863 ns。上述结果展示了时钟调度对同吞吐率功耗的影响。[功耗数据](data/hardware_power.csv) · [中间档回放](data/hardware_mid/summary.json) · [同频对照](data/hardware_mid_equal_clock/summary.json) · [低速与全速档回放](../results/hardware_current.json)

![图 7. 布线后资源消融与动态功耗估计](figures/fig07_hardware_ablation.png)

**图 7.** （a）xczu28dr 上 A–D 结构关于状态共享和调度方式的资源消融。（b）在匹配的有效吞吐率下，对 B 和 C 回放相同激励，以 RTL SAIF 活动进行布线后动态功耗估计。堆叠项为 Vivado 报告中的功耗分量。C* 为时钟降至与 B 一致的 184.32 MHz 的折叠核 C。[矢量 PDF](figures/fig07_hardware_ablation.pdf)

### C. 同一 OPA 的线性化与实发功率配平

冷态 OPA 线性化使用三条留出记录。每条含四个 1,024 点矩形 OFDM 符号和 28 个有效 QPSK 子载波，采样率为 737.28 MS/s，目标带宽约 20 MHz。射频输出 NMSE 相对于固定复目标计算。Welch 法使用 1,024 点 Hann 窗、512 点重叠，把符号切换处的泄漏纳入频谱。主带和各邻带积分带宽均为 20.88 MHz。图 8 对比未经预失真的等幅 OPA、$2\times2$ FIR、18/14 定点 R4 及完整 CM/DM 模型。18/14 R4 的输出 NMSE 和两侧取较差的 Welch ACPR 中位数分别为 −24.776 dB 和 −20.014 dBc。表 I 的历史公共 SCS 成绩采用不同 PA 和周期频谱估计器。

![图 8. 冷态 OPA 的 AM/AM、AM/PM 和 Welch 频谱。](figures/fig08_linearization.png)

**图 8.** （a）和（b）为记录 8101 的 AM/AM 及 AM/PM，AM/PM 定义为 $\arg(ys^*)$，阈值为 $|s|\ge0.1\sqrt{\mathrm W}$。（c）为三条记录的 Welch 频谱，以各方案的带内积分功率为基准。[矢量图](figures/fig08_linearization.pdf) · [逐记录线性化](data/rf_cold_linearization.csv) · [功率谱密度](data/rf_psd.csv)

在原来的同 OFDM 命令实验中，直接施加等幅和混合参考时，平均射频输出的中位数均为 2.747 W，漏极功耗从 5.911 W 降至 5.218 W。拟合两条轨迹的 18/14 R4 分别输出 2.756 W 和 2.761 W，DE 从 46.83% 提高至 53.50%，PAE 从 44.74% 提高至 51.54%。固定目标 NMSE 由 −28.31 dB 变为 −24.78 dB，表明拟合精度也需纳入比较。[原 OFDM 输入扫描](../tmtt_ofdm_sweep/tmtt_ofdm_power.pdf) · [逐记录输出指标](../results/test_metrics.csv)

新增实验从一条单位 RMS 波形出发，对 $P=0.4,0.8,1.2,1.6,2.0,2.4$ W 构造共同目标 $\sqrt P\,x[n]$，分别比较四种驱动。两条直驱曲线采用相同 OPA 的等幅与混合逆轨迹。两条拟合曲线使用相同 R4 结构与 18/14 位格式，系数沿用训练时冻结的值。每条波形、每种方案仅调预失真前的一个实标量，使 OPA 原样求解的实际平均输出配平。全部 72 条记录的最大功率偏差为 2.89 µW，均满足物理工作域约束。

0.4 W 时，两条直驱的辅路导通比例均为零，DE 均约 22.32%。2.0 W 下，等幅和混合参考直驱的 DE 分别为 44.22% 和 47.92%，PAE 分别为 42.48% 和 46.44%。同为 18/14 位的两组 R4 在 2.0 W 下把漏极直流从 4.492 W 降至 4.105 W，DE 从 44.53% 提高到 48.73%，PAE 从 42.77% 提高到 47.23%，有效子载波 EVM 从 2.66% 变为 3.78%。此点混合 R4 的辅路导通样点占 9.32%，等幅 R4 为 19.45%。这说明混合模式会按目标调整开启区间。2.4 W 时，两组 R4 的 DE 为 46.01% 和 51.59%，EVM 为 2.38% 和 3.49%。[六档等输出数据](data/opa_matched_summary.csv) · [逐记录功率与导通](data/opa_matched_records.csv)

另用四条独立训练记录和两条验证记录做分档重拟合，保持 R4 结构及 18/14 格式。0.4 W 下，等幅和混合 R4 的 EVM 分别从 5.746%、6.851% 降至 0.719%、0.641%。在 2.0 W 分档拟合中，等幅与混合 R4 的 DE 为 44.50% 和 48.29%，EVM 为 1.755% 和 2.855%。在 2.4 W，局部混合候选未通过验证时的安全与定点筛选，主实验继续采用已通过全部六档的冻结系数。重拟合的结果支持将深回退精度与训练工作区联系起来。[分档重拟合数据](data/opa_matched_refit_summary.csv) · [筛选记录](data/opa_matched_refit_manifest.json)

![补图 S1. 同一 OPA 六档等输出驱动消融。](figures/fig11_opa_matched_output.png)

**补图 S1.** 实际合路输出功率配平后，在同一 OPA 上对比等幅、混合参考直驱及各自的冻结定点 R4。（a）DE。（b）PAE。（c）漏极直流功率。（d）子载波 EVM。辅路导通比例见逐档数据。[矢量图](figures/fig11_opa_matched_output.pdf) · [实验口径](opa_matched_evidence.md)

### D. 文献 SSPA 与 OPA 的六种等发射功率方案

系统对照采用同样的六档实际平均发射功率。三个单路方案为文献 SSPA 直接传输 OFDM、加一维 DPD、加 $\mu$-law 与一维 DPD。三个 OPA 方案为等幅定差相直驱、等幅参考拟合 R4 与混合参考拟合 R4。两组 OPA R4 与补图 S1 复用同一批输出波形。只有压扩方案在信息支路执行逆扩展。六条链路按同样的相位、增益校正和带内 SINR 定义评估。发射功率匹配由 PA 之前的命令标量实现。

链路损耗为 30 dB。所有功率点共用一个分裂后接收噪声功率，以 2.0 W 发射且无分裂的理想占用带宽 SNR 为 24 dB 标定。同一 OFDM 记录上的六种方案共用噪声实现。各功率点按 $\rho=0.05$ 到 $0.95$ 进行 12 档测量，每条记录使用 64 组噪声。每种方案在单一功率和分裂档的 BER 分母为 43,008 比特。在表 V 中另检验三条留出记录是否同时满足子载波 EVM 不大于 8% 和较差侧 Welch ACPR 不高于 −18 dBc。这两个门槛用于本仿真内的可比性，有限带宽与不加窗 OFDM 的波形条件见上节。表内 EVM 为无噪声时的子载波指标。

**表 V. 六方案在 2.0 W 实际平均发射功率、接收分裂比例 0.5 下的比较。**

| 方案 | 漏极直流或代理 (W) | DE (%) | PAE (%) | 收能 (µW) | EVM (%) | ACPR (dBc) | SINR (dB) | 三记录均达到波形门槛 |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| 文献 SSPA，OFDM | 40.000† | 5.00† | — | 456.70 | 3.78 | -20.13 | 20.27 | 是 |
| 文献 SSPA + 1-D DPD | 40.000† | 5.00† | — | 447.65 | 0.14 | -20.38 | 21.03 | 是 |
| 文献 SSPA + $\mu$-law + 1-D DPD | 40.000† | 5.00† | — | 459.97 | 0.18 | -19.82 | 20.70 | 是 |
| OPA，等幅定差相直驱 | 4.315 | 46.35 | 44.74 | 465.14 | 10.16 | -18.99 | 17.33 | 否 |
| OPA，等幅参考 R4 | 4.492 | 44.53 | 42.77 | 447.71 | 2.66 | -20.09 | 20.65 | 是 |
| OPA，混合参考 R4 | 4.105 | 48.73 | 47.23 | 448.65 | 3.78 | -19.78 | 20.30 | 是 |

† 文献 SSPA 的数据采用 20 W 饱和尺度和常流 Class-A 理想直流口径。三种 SSPA 的同功率 DE 由该假设确定。表中发射功率均为每条记录的实际模型输出。六档共 108 条发射记录的最大配平误差为 0.273 µW。本表的 2.0 W 档在 $ρ=0.5$ 后进入整流器的平均输入约为 1 mW。

![图 9. SSPA 与 OPA 的等发射功率比较和信息—收能曲线。](figures/fig09_swipt_tradeoff.png)

**图 9.** （a）六档等发射功率的无噪声子载波 EVM。（b）$\rho=0.5$ 时的接收直流功率。（c）OPA 漏极模型与 SSPA 的常流 Class-A 效率推算。（d）2.0 W 时改变功率分裂比例得到的有效 SINR 与收能关系。[矢量图](figures/fig09_swipt_tradeoff.pdf) · [同发射功率汇总](data/fernandez_system_summary.csv) · [SINR、BER 与功率分裂](data/fernandez_system_split.csv)

在 2.0 W，混合 R4 和 SSPA 加一维 DPD 的收能分别为 448.65 和 447.65 µW，无噪声 EVM 分别为 3.78% 和 0.138%，有效 SINR 分别为 20.30 和 21.03 dB。压扩 SSPA 的收能为 459.97 µW，SINR 为 20.70 dB。同一 OPA 的等幅定差相直驱有较高收能，但 2.0 W 下未通过设定的子载波 EVM 门槛。该档 $ρ=0.5$ 时六组均在 43,008 比特中未观察到误码。在 0.4 W，文献 SSPA 原始与有限阶 DPD 的 EVM 分别为 0.604% 和 0.395%。有效 SINR 和收能随功率与波形失真变化。

若取得 SSPA 的独立漏极效率，可在同输出及分裂下计算两种方案的收能/漏极供电临界值。令 $H$ 为接收负载直流，等效条件为 $\eta_{\mathrm{SSPA,eq}}=\eta_{\mathrm{OPA}}H_{\mathrm{OPA}}/H_{\mathrm{SSPA}}$。2.0 W 时，SSPA 一维 DPD 与压扩一维 DPD 相对于混合 OPA 的临界 DE 分别为 48.83% 和 47.53%。该临界值只比较漏极供电和收能。驱动级、RFSoC 数字核及电源转换开销按各自实际供电边界另计。 [六档逐记录发射数据](data/fernandez_system_launch_records.csv) · [逐记录接收端结果](data/fernandez_system_receiver_records.csv)

另对已冻结的混合 R4 以 0.5 dB 步长扫描 −21 到 −10 dBFS，按式（10）的射频约束、输出 NMSE 不高于 −20 dB、PA 与驱动级供电不超过 7 W、接收 DC 不低于 10 µW 筛选。分裂固定为 0.5。25、30、40 dB 链路损耗分别有 10、10、5 个合格点，分式算法与全枚举均选中 −10 dBFS，且最大收能与最高比值在这些网格中重合。三个留出记录在各选定点均满足约束。30 dB 时，验证记录的收能为 459.48 µW，PA 与驱动级供电合计 4.266 W，留出记录的比值范围为 0.01040%–0.01076%。[分式扫描及选点轨迹](data/system_conditions.json)

先前的独立 ADS 试验以固定幅度扫角模型和相位适配 R4 作可行性对照。两种配置平均漏极功耗均为 21.317 W，估计收能分别为 300.70 和 306.09 µW。该场景的发射频率为 3.5 GHz，整流采用 915 MHz 曲线代理，全部接收射频功率送入整流器。该结果对应独立的相位投影、OFDM 激励和负载模型。[历史 ADS 扫角对照与复算数据](../../docs/ads_phase_sweep/README.md)

### E. 相同接收直流功率下的发射供电开销

当接收端模拟采能直流功率统一为 110.867 µW 时，等幅参考的 PA 漏极和驱动级联合供电为 6.675 W，优化轨迹的对应供电为 5.742 W。因此，增量 DPD 功耗的盈亏平衡点为 0.933 W。图 10 将各调度方案下 OOC 算术核的动态功耗计入预算，设定链路衰减为 40 dB、驱动级效率为 40%，公共附加供电为零。该预算假定全部接收射频功率用于采能，等幅参考的增量 DPD 供电计为零。按此供电边界计算，B/C 相对基准的发射供电降幅在 1 MS/s 下为 8.15%/10.71%，在 368.64 MS/s 下为 −0.06%/−5.42%，在 737.28 MS/s 下为 −2.18%/−10.25%。负降幅对应供电增加。B 在中间档的降幅接近估计精度下的盈亏平衡点，而同频 C* 在该档的模拟降幅为 1.86%。这些比较固定同一捕获窗口的射频功率，只考查数字调度的影响。数字服务速率设置为 1 和 368.64 MS/s 时，预算继续沿用以 737.28 MS/s 模拟的射频波形。报告的供能效率为模拟接收直流功率除以模拟发射供电功率。板级电源、射频数据转换器、功率分配器及其余数字链路的开销有待单独测量。[供电假设及公共开销敏感性数据](data/hardware_supply.csv)

![图 10. 相同接收直流功率下的模拟发射供电与效率](figures/fig10_supply_efficiency.png)

**图 10.** 固定 110.867 µW 接收端负载直流功率时的发射供电估计，以及每瓦发射供电对应的接收直流功率。各调度方案间仅算术核动态功耗变化。虚线为等幅轨迹下的 PA 与驱动级供电，增量 DPD 供电计为零。中间档的 C* 采用与 B 相同的 184.32 MHz 时钟。[矢量 PDF](figures/fig10_supply_efficiency.pdf)

### F. 与代表性文献结果的对照

**表 VI. 代表性 DPD、OPA 与 SWIPT 研究的公开实验条件。**

表中列出各研究报告的工作条件。采样率指文中给出的基带速率或加速器吞吐率。各研究的时钟、处理范围、器件世代、PA 拓扑、驱动条件及功耗估计方法均有差异。PA 效率和整流效率只对应表列射频工作点。

| 工作 | PA 或信号条件 | DPD 方法 | 采样率（MS/s） | FPGA 与 DSP 数量 | 数字动态功耗（W） | PA 漏极效率（%） | $\eta_{PA}\eta_{EH}$（%） |
|---|---|---|---:|---|---|---:|---:|
| Zeng 等（2025）[3] | 实测非对称 AB/C Chireix GaN OPA，2.58 GHz，20 MHz 5G NR，PAPR 为 8 dB，平均射频输出 37.8 dBm | DVR DPD | — | — | — | 58.3 | — |
| Li 等（2023）[4] | 包络跟踪 PA，信号带宽最高 200 MHz | 包络生成、泄漏抵消与 I/Q DPD | 基带 614.4 | RFSoC，DSP 数量未核实 | — | — | — |
| Li 等（2024）[5] | 频响不平坦的终端 PA，NR QPSK-OFDM，基于 MATLAB 的 2 GHz 射频实验 | 增量式带宽及频率相关 GMP，约束 DOMP | PA 实验 614.4 | XCZU28DR，**每个基函数 MCU** 占用 5 个 DSP | — | — | — |
| Fernández 等（2024）[1] | SSPA 仿真，512 子载波 QPSK-OFDM，AWGN，发射射频功率 30 dBm，采能输入 0 dBm | 标量 DPD、$\mu$ 律压缩及接收端扩展 | — | — | — | 31.8 | 14.5 |
| Versluis 等（2025）[6] | 3.5 GHz GaN Doherty PA 的 20 MHz、64-QAM 数据集 | 剪枝 PNTDNN | 170，每周期 1 样点 | Zynq-7Z010，66 个 DSP | 0.241，基于活动注入的实现后仿真 | — | — |
| Wu 等（2024）[7] | 160 MHz 1024-QAM OFDM | 采用量化感知训练的混合精度 GRU | 基带 640 | — | 推理功耗为基准的约 $1/2.8$，依据 7 nm 算术与存储能耗模型 | — | — |
| Dusari 等（2026）[8] | 宽带数字预失真 | 低复杂度两级 GMP | — | RFSoC，DSP 数量未核实 | — | — | — |
| 本文，匹配捕获窗口 | 冷态模型下的非对称 AB/C OPA，QPSK-OFDM，平均射频输出 2.980 W，链路衰减设为 40 dB | 36 复系数 R4，共享状态和模态折叠 | 737.28 百万复数样点对/秒 | XCZU28DR 上的 OOC 核，并行/折叠分别为 436/228 个 DSP48E2 | 满吞吐并行/折叠分别为 1.079/1.617，SAIF 估计 | 54.54 | 20.29 |

破折号表示相应工作条件下的数据尚未核实。Li 等（2024）表 I 报告 18 位实现后的最小计算单元（MCU）开销。其 758.2/703.7 MHz 分别为不可调/可调 MCU 的最高采样率，表 VI 的 614.4 MS/s 来自单独的 PA 实验。Versluis 等的表 II–III 在同一活动注入仿真中给出 0.164 W 静态功耗和 0.405 W 总功耗，对应 2298 个 LUT、1724 个 FF、66 个 DSP 和 13 个 BRAM。其 DPD 仿真使用实测 Doherty 数据集。Wu 等根据算术运算和访存能耗估计推理功耗。Dusari 等一项引用其题名明确给出的两级 GMP 设计，具体性能参数留空。

Fernández 等报告的 14.5% 为 PA 与采能级转换效率之积，计算中省去传播和储能因素。其表 I（第 1689 页）按“PA 效率 / 采能效率 / 乘积”给出基本 OFDM 的 19.9% / 43.4% / 8.6%、标量 DPD 的 26.7% / 42.9% / 11.4%、仅压扩的 23.3% / 45.9% / 10.7%，以及 DPD 与压扩联合的 31.8% / 45.5% / 14.5%。该研究使用软饱和过渡的 SSPA AM/AM 模型。其中 PA 效率反比于 PAPR 的表达式针对恒流 A 类工作条件。其 AWGN 与衰落仿真在所考察的工作条件下仅呈现有限的信息传输性能下降。[正式发表论文](https://doi.org/10.1109/TGCN.2024.3405627) · [表 I 数据转录](data/literature_fernandez_table_i.csv)

本文的数据对应编号 8101 的独立记录中自样点偏移 128 开始的 2048 样点捕获窗口。PA 漏极直流功率为 5.464 W，计入链路衰减后的接收射频功率为 297.968 µW，采能所得直流功率为 110.867 µW。由此得到表中的 PA 效率与采能效率乘积 20.29%，计入衰减后的 PA 漏极至接收直流效率估计为 0.002029%。纳入模拟驱动级直流功率与算术核动态功耗后，满吞吐折叠核 C 对应的增量供电至接收直流效率为 0.001507%。接收功率分配、链路预算、PA 集成程度及仪器在各研究之间均有差异。本文 FPGA 比较采用表 III 和表 IV 所列同器件配对实验。[同窗口分级供电预算](../results/energy_current.csv) · [切换活动捕获与功耗估计](../results/hardware_current.json)

## VI. 结论

在同一非对称 OPA 内进行实际等输出功率对照，表明混合驱动的收益随负载调制状态变化。当平均输出为 0.4 W 时，两个直接参考的辅路均截止，DE 约为 22.32%。在 2.0 W 时，混合 R4 相对等幅 R4 使 DE 提高 4.20 个百分点、漏极功耗降低约 0.387 W，子载波 EVM 增加约 1.13 个百分点。独立的文献 SSPA 对照显示，有限阶一维 DPD 在所测 2.0 W 条件下有较低 EVM，系统的效率排序仍依赖实测 SSPA 供电曲线和工作点。共享状态和时分折叠显著减少了算术资源。同吞吐的布线后回放也表明，时钟频率会改变动态功耗收益。支路标定、实际宽带电热状态、整流动态、整板功耗和集成台架测量是进一步验证系统结论所需的证据。

## 参考文献

[1] S. Fernández, F. J. López-Martínez, F. H. Gregorio, and J. Cousseau, “Companding and predistortion techniques for improved efficiency and performance in SWIPT,” *IEEE Trans. Green Commun. Netw.*, vol. 8, no. 4, pp. 1676–1691, Dec. 2024. [doi: 10.1109/TGCN.2024.3405627](https://doi.org/10.1109/TGCN.2024.3405627)

[2] Y. Zhang and B. Clerckx, “Waveform design for wireless power transfer with power amplifier and energy harvester non-linearities,” *IEEE Trans. Signal Process.*, vol. 71, pp. 2638–2653, 2023. [doi: 10.1109/TSP.2023.3278374](https://doi.org/10.1109/TSP.2023.3278374)

[3] B. H. Zeng, W. S. Chan, S. Y. Zheng, X. Y. Zhou, and S. Chen, “An efficient asymmetric outphasing power amplifier with extended back-off range for 5G applications,” *IEEE Trans. Circuits Syst. I, Reg. Papers*, vol. 72, no. 1, pp. 143–154, Jan. 2025. [doi: 10.1109/TCSI.2024.3483933](https://doi.org/10.1109/TCSI.2024.3483933)

[4] W. Li, N. Bartzoudis, J. Rubio Fernández, D. López-Bueno, G. Montoro, and P. L. Gilabert, “FPGA implementation of a linearization system for wideband envelope tracking power amplifiers,” *IEEE Trans. Microw. Theory Techn.*, vol. 71, no. 4, pp. 1781–1792, Apr. 2023. [doi: 10.1109/TMTT.2022.3217842](https://doi.org/10.1109/TMTT.2022.3217842)

[5] W. Li, Y. Guo, G. Montoro, and P. L. Gilabert, “A scalable bandwidth and frequency-dependent DPD linearizer for user equipment power amplifiers with nonflat frequency response,” *IEEE Trans. Microw. Theory Techn.*, vol. 72, no. 5, pp. 2870–2882, May 2024. [doi: 10.1109/TMTT.2023.3324445](https://doi.org/10.1109/TMTT.2023.3324445)

[6] M. Versluis, Y. Wu, and C. Gao, “SparseDPD: A sparse neural network-based digital predistortion FPGA accelerator for RF power amplifier linearization,” in *Proc. 35th Int. Conf. Field-Program. Logic Appl. (FPL)*, 2025, pp. 154–158. [doi: 10.1109/FPL68686.2025.00031](https://doi.org/10.1109/FPL68686.2025.00031) · [Open manuscript](https://arxiv.org/html/2506.16591v1)

[7] Y. Wu, A. Li, M. Beikmirza, G. D. Singh, Q. Chen, L. C. N. de Vreede, M. Alavi, and C. Gao, “MP-DPD: Low-complexity mixed-precision neural networks for energy-efficient digital predistortion of wideband power amplifiers,” *IEEE Microw. Wireless Technol. Lett.*, vol. 34, no. 6, pp. 817–820, Jun. 2024. [doi: 10.1109/LMWT.2024.3386330](https://doi.org/10.1109/LMWT.2024.3386330) · [Open manuscript](https://arxiv.org/html/2404.15364v1)

[8] N. R. Dusari, M. Ahmed, and M. Rawat, “Hardware-efficient digital predistortion implementation using a reduced-complexity two-stage GMP architecture on RFSoC,” *IEEE Trans. Circuits Syst. I, Reg. Papers*, vol. 73, no. 12, pp. 8744–8757, Dec. 2026. [doi: 10.1109/TCSI.2026.3739404](https://doi.org/10.1109/TCSI.2026.3739404)

[9] M. Mengozzi, A. M. Angelotti, G. P. Gibiino, C. Florian, and A. Santarelli, “Joint dual-input digital predistortion of supply-modulated RF PA by surrogate-based multi-objective optimization,” *IEEE Trans. Microw. Theory Techn.*, vol. 70, no. 1, pp. 35–49, Jan. 2022. [doi: 10.1109/TMTT.2021.3121385](https://doi.org/10.1109/TMTT.2021.3121385)

[10] K. Momor, B. Khan, A. Pärssinen, and N. Tervo, “A variable envelope outphasing concept for transmitter linearization,” in *Proc. IEEE Top. Conf. RF/Microw. Power Amplif. Radio Wireless Appl. (PAWR)*, 2025, pp. 63–66. [doi: 10.1109/PAWR63954.2025.10904037](https://doi.org/10.1109/PAWR63954.2025.10904037)

[11] Ö. T. Demir and E. Björnson, “The Bussgang decomposition of nonlinear systems: Basic theory and MIMO extensions,” *IEEE Signal Process. Mag.*, vol. 38, no. 1, pp. 131–136, Jan. 2021. [doi: 10.1109/MSP.2020.3025538](https://doi.org/10.1109/MSP.2020.3025538)

[12] B. Clerckx and E. Bayguzina, “Waveform design for wireless power transfer,” *IEEE Trans. Signal Process.*, vol. 64, no. 23, pp. 6313–6328, Dec. 2016. [doi: 10.1109/TSP.2016.2601284](https://doi.org/10.1109/TSP.2016.2601284)

[13] W. Dinkelbach, “On nonlinear fractional programming,” *Manage. Sci.*, vol. 13, no. 7, pp. 492–498, Mar. 1967. [doi: 10.1287/mnsc.13.7.492](https://doi.org/10.1287/mnsc.13.7.492)
