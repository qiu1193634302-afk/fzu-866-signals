# 模块三 & 六：傅里叶级数、傅里叶变换、帕塞瓦尔能量与相关/功率谱

## 1. 周期信号傅里叶级数与频谱图（福大第四题常客）

### 1.1 两种形式与单/双边频谱转换规范
1. **三角形式（单边谱）**：
   $$f(t) = C_0 + \sum_{n=1}^{+\infty} C_n \cos(n\omega_0 t + \varphi_n), \quad C_n > 0,\ \varphi_n \in (-\pi, \pi]$$
   - **铁律**：画单边幅相谱前，**必须将所有谐波统一化为「正系数 $\cos$」形式**！
   - 常用化简公式：
     - $A\sin(\omega t + \theta) = A\cos\bigl(\omega t + \theta - \frac{\pi}{2}\bigr)$；
     - $-A\cos(\omega t + \theta) = A\cos(\omega t + \theta \pm \pi)$（选加减 $\pi$ 使相位落在 $(-\pi, \pi]$ 内）；
     - 同频叠加：$a\cos(\omega t) + b\sin(\omega t) = \sqrt{a^2+b^2}\cos(\omega t - \varphi)$，其中 $\varphi = \mathrm{atan2}(b, a)$（务必按 $(a, b)$ 所在象限确定 $\varphi$！）。
2. **指数形式（双边谱）**：
   $$f(t) = \sum_{n=-\infty}^{+\infty} F_n e^{jn\omega_0 t}, \qquad F_n = \frac{1}{T}\int_{-T/2}^{T/2} f(t)e^{-jn\omega_0 t}\dd t$$
   - **单边谱 $\leftrightarrow$ 双边谱换算口诀**：
     - 直流分量：$F_0 = C_0$（**高度不变**）；
     - 谐波幅度：$|F_n| = |F_{-n}| = \dfrac{C_n}{2}$（**幅度减半，关于纵轴偶对称**）；
     - 谐波相位：$\varphi(n\omega_0) = \varphi_n$，$\varphi(-n\omega_0) = -\varphi_n$（**关于原点奇对称**）。
3. **周期波形求 $F_n$ 与傅里叶变换 $F(j\omega)$ 的万能捷径**（2022/2023 四、2024 五）：
   - 取出一个周期波形 $f_0(t)$，求其非周期傅里叶变换 $F_0(j\omega)$（常用**微分法**或门/三角脉冲公式）；
   - 直接代入：$F_n = \left.\dfrac{1}{T}F_0(j\omega)\right|_{\omega = n\omega_0}$（其中 $\omega_0 = \frac{2\pi}{T}$）；
   - 周期信号傅里叶变换：$F(j\omega) = 2\pi\displaystyle\sum_{n=-\infty}^{+\infty} F_n\,\delta(\omega - n\omega_0)$。
   - **零频验算**：$F_0$ 必须等于一个周期内波形的面积除以周期 $T$！

---

## 2. 傅里叶变换核心变换对与性质速查

### 2.1 必背常用变换对
| 时域信号 $f(t)$ | 频域函数 $F(j\omega)$ | 备注 / 易错点 |
| :--- | :--- | :--- |
| $\delta(t)$ | $1$ | $1 \leftrightarrow 2\pi\delta(\omega)$ |
| $u(t)$ | $\pi\delta(\omega) + \dfrac{1}{j\omega}$ | $\mathrm{sgn}(t) \leftrightarrow \dfrac{2}{j\omega}$ |
| $e^{-at}u(t)\ (a>0)$ | $\dfrac{1}{a + j\omega}$ | $e^{at}u(-t) \leftrightarrow \dfrac{1}{a - j\omega}$ |
| $e^{-a|t|}\ (a>0)$ | $\dfrac{2a}{a^2 + \omega^2}$ | $te^{-a|t|} \leftrightarrow \dfrac{-j4a\omega}{(a^2+\omega^2)^2}$ |
| $G_{\tau}(t)$（宽 $\tau$ 门函数） | $\tau\,\mathrm{Sa}\!\left(\dfrac{\omega\tau}{2}\right)$ | $\mathrm{Sa}(Wt) \leftrightarrow \dfrac{\pi}{W}G_{2W}(\omega)$ |
| $\Delta_{2\tau}(t)$（高 1、底宽 $2\tau$ 三角） | $\tau\,\mathrm{Sa}^2\!\left(\dfrac{\omega\tau}{2}\right)$ | 两个 $G_\tau(t)$ 卷积除以 $\tau$ |
| $\cos(\omega_0 t)$ | $\pi[\delta(\omega-\omega_0)+\delta(\omega+\omega_0)]$ | $\sin(\omega_0 t) \leftrightarrow j\pi[\delta(\omega+\omega_0)-\delta(\omega-\omega_0)]$ |
| $\delta_T(t)=\sum_{n=-\infty}^{\infty}\delta(t-nT)$ | $\omega_0\sum_{n=-\infty}^{\infty}\delta(\omega-n\omega_0)$ | $\omega_0 = \frac{2\pi}{T}$ |
| $\dfrac{1}{\pi t}$ | $-j\,\mathrm{sgn}(\omega)$ | **希尔伯特变换核**（2024 四重点！） |

### 2.2 必背性质与易错符号
- **尺度变换**：$f(at) \leftrightarrow \dfrac{1}{|a|}F\!\left(j\dfrac{\omega}{a}\right)$；
- **时移与尺度组合**：$f(at - t_0) \leftrightarrow \dfrac{1}{|a|}F\!\left(j\dfrac{\omega}{a}\right)e^{-j\frac{\omega}{a}t_0}$（先平移后尺度最不易错！）；
- **频移（调制）**：$f(t)e^{\pm j\omega_0 t} \leftrightarrow F[j(\omega \mp \omega_0)]$；$f(t)\cos(\omega_0 t) \leftrightarrow \frac{1}{2}[F(j(\omega-\omega_0))+F(j(\omega+\omega_0))]$；
- **时域微分**：$f^{(n)}(t) \leftrightarrow (j\omega)^n F(j\omega)$；
- **时域积分**：$\int_{-\infty}^{t} f(\tau)\dd\tau \leftrightarrow \pi F(0)\delta(\omega) + \dfrac{F(j\omega)}{j\omega}$（**切勿漏掉 $\pi F(0)\delta(\omega)$ 直流项！**）；
- **频域微分**：$(-jt)^n f(t) \leftrightarrow \dfrac{\dd^n F(j\omega)}{\dd\omega^n}$，即 $t f(t) \leftrightarrow j\dfrac{\dd F(j\omega)}{\dd\omega}$；
- **对称性（互易性）**：若 $f(t) \leftrightarrow F(j\omega)$，则 $F(jt) \leftrightarrow 2\pi f(-\omega)$；
- **时域与频域卷积**：$f_1(t)*f_2(t) \leftrightarrow F_1(j\omega)F_2(j\omega)$；$f_1(t)f_2(t) \leftrightarrow \dfrac{1}{2\pi}F_1(j\omega)*F_2(j\omega)$（**切勿漏掉 $\frac{1}{2\pi}$！**）；
- **原点面积关系**：$F(0) = \displaystyle\int_{-\infty}^{+\infty} f(t)\dd t$；$f(0) = \dfrac{1}{2\pi}\displaystyle\int_{-\infty}^{+\infty} F(j\omega)\dd\omega$。

---

## 3. 帕塞瓦尔定理、相关函数与功率谱（第六章核心）

### 3.1 能量信号（Energy Signal）
- **总能量（帕塞瓦尔定理）**：
  $$E = \int_{-\infty}^{+\infty}|f(t)|^2\dd t = \frac{1}{2\pi}\int_{-\infty}^{+\infty}|F(j\omega)|^2\dd\omega = R(0)$$
- **能量谱密度与自相关函数**：
  $$\mathcal{E}(\omega) = |F(j\omega)|^2, \qquad R(\tau) = \int_{-\infty}^{+\infty} f(t)f^*(t-\tau)\dd t \xleftrightarrow{\;\mathcal{F}\;} |F(j\omega)|^2$$
- **过 LTI 系统后的输出能量**：$E_y = \dfrac{1}{2\pi}\displaystyle\int_{-\infty}^{+\infty} |H(j\omega)|^2 |F(j\omega)|^2\dd\omega$（如理想滤波器筛选 50% 能量求截止频率 $\omega_0$，见模拟卷 4 四）。

### 3.2 功率信号（Power Signal）—— 福大 2020–2026 连年必考！
- **自相关函数定义**：$R(\tau) = \lim_{T\to\infty}\dfrac{1}{T}\displaystyle\int_{-T/2}^{T/2} f(t)f^*(t-\tau)\dd t$。
- **高频速记结论（务必区分双边全时域 vs 单边 $u(t)$！）**：
  1. 直流常数 $A$（全时域）：$R(\tau) = A^2$；若为单边 $Au(t)$，则 $R(\tau) = \dfrac{A^2}{2}$！
  2. 全时域正/余弦 $A\cos(\omega_0 t + \varphi)$ 或 $A\sin(\omega_0 t + \varphi)$：
     $$R(\tau) = \frac{A^2}{2}\cos(\omega_0\tau)$$
  3. **单边正/余弦 $A\cos(\omega_0 t + \varphi)u(t)$ 或 $A\sin(\omega_0 t + \varphi)u(t)$（2022 六、2026 三、3 经典陷阱！）**：
     $$R(\tau) = \frac{A^2}{4}\cos(\omega_0\tau)$$
     （因 $t < 0$ 时信号为 0，在 $[-T, T]$ 上平均积分时仅剩半个区间 $[0, T]$ 有效，故功率与自相关**严格减半**！考场建议像 2026 标准答案那样写出 $\lim_{T\to\infty}\frac{1}{2T}\int_{\tau}^{T}$ 的推导过程拿满步骤分。）
  4. **不同频率分量叠加**：不同频率正弦/直流信号互相关为 $0$，总自相关等于各分量自相关之和；若遇到**乘积项**（如 $[1+\sin(100\pi t)]\cos(600\pi t)$，2023 六），必须先用**积化和差**展开成不同频率余弦/正弦之和！若遇到**同频正余弦叠加**（如 $4\cos 3t + 3\sin 3t$），先用**辅助角公式**合并成 $5\cos(3t-\theta)$！
- **维纳-辛钦定理（Wiener-Khinchin）**：
  $$P(\omega) = \mathcal{F}\bigl[R(\tau)\bigr]$$
  - $A^2 \leftrightarrow 2\pi A^2\delta(\omega)$；
  - $B\cos(\omega_0\tau) \leftrightarrow \pi B\bigl[\delta(\omega-\omega_0)+\delta(\omega+\omega_0)\bigr]$。
- **功率信号通过 LTI 系统 $H(j\omega)$**：
  $$P_r(\omega) = |H(j\omega)|^2 P_e(\omega)$$
  利用冲激筛选性，只需将 $|H(j\omega)|^2$ 在各冲激频率 $\omega = 0, \pm\omega_i$ 处的值代入即可！
- **平均功率计算（三法互验）**：
  $$P = R(0) = \frac{1}{2\pi}\int_{-\infty}^{+\infty} P(\omega)\dd\omega = |F_0|^2 + \sum_{n=1}^{\infty}\frac{|C_n|^2}{2} = \sum_{n=-\infty}^{+\infty}|F_n|^2$$
