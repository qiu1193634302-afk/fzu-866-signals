# 模块五：无失真传输、全通/最小相移、调制解调与抽样定理

## 1. 无失真传输、理想滤波器、全通与最小相移系统

### 1.1 无失真传输条件
- **时域条件**：$y(t) = K x(t - t_d)$（$K \neq 0$ 为常数增益，$t_d$ 为常数时延）；
- **频域条件**：$H(j\omega) = K e^{-j\omega t_d}$，即在信号占据的频带内（若问「系统本身是否为无失真传输系统」，则需在**全频率范围**内）：
  1. 幅频特性 $|H(j\omega)| = |K|$ 为非零常数；
  2. 相频特性 $\varphi(\omega) = -\omega t_d$（过原点的直线，斜率 $-t_d$ 为常数；若 $K < 0$ 则允许整体附加 $\pm\pi$）。
- **常考辨析（模拟卷 1 六、模拟卷 4 九）**：
  - 若 $|H(j\omega)|$ 仅在 $[-10, 10]$ 为常数、$\varphi(\omega)$ 仅在 $[-5, 5]$ 为过原点直线，则**系统本身不是无失真传输系统**，但对最高频率 $< 5$ 的带限信号可实现无失真传输；
  - 对非过原点直线相位（如分段线性相位 $\varphi(\omega) = -\omega t_0 + \varphi_0$），注意区分群时延与载波相移（见 2021 四、模拟卷 3 七）。

### 1.2 全通系统与最小相移系统（模拟卷 3 一2、卷 5 八、卷 6 二2）
- **全通系统**：对所有 $\omega$ 满足 $|H(j\omega)| = C$（常数），只改变相位不改变幅度（传输正弦复合信号时**仅引起相位失真，无幅度失真**）。
  - 连续因果全通系统零极点特征：极点全部在左半 $s$ 平面，**零点与极点关于虚轴 $j\omega$ 对称**（如 $H(s) = \dfrac{1-s}{1+s}$）。
- **最小相移系统**：因果稳定，且**所有极点与所有零点均严格位于左半 $s$ 平面**（连续）或**单位圆内**（离散）。
  - **由 $|H(j\omega)|^2$ 反推最小相移 $H(s)$**：利用实系统 $|H(j\omega)|^2 = \left.H(s)H(-s)\right|_{s=j\omega}$，令 $\omega = \frac{s}{j}$（即 $\omega^2 = -s^2$）因式分解，把全部**左半平面零点与左半平面极点**归给 $H(s)$（注意可能差一个 $\pm$ 符号！）。

---

## 2. 调制解调与频分复用（福大第五/六题核心）

### 2.1 六大高频调制解调结构模板
1. **双边带抑制载波（DSB-SC）与相干解调**：
   - 调制：$s(t) = m(t)\cos(\omega_c t) \leftrightarrow \frac{1}{2}[M(j(\omega-\omega_c)) + M(j(\omega+\omega_c))]$，不混叠条件 $\omega_c \ge \omega_m$；
   - 相干解调乘 $\cos(\omega_c t + \varphi)$：$s_2(t) = \frac{1}{2}\cos(\varphi)\,m(t) + \frac{1}{2}m(t)\cos(2\omega_c t + \varphi)$，经低通滤波器（$\omega_m \le \omega_c^{\text{LPF}} \le 2\omega_c - \omega_m$，增益 $K$）输出 $y(t) = \frac{K}{2}\cos(\varphi)\,m(t)$；
   - **相偏影响**：$\varphi = \pm\frac{\pi}{2}$ 时输出恒为 $0$（正交零点效应）。
2. **不要求相位同步的正交解调系统（2025 六、模拟卷 3 五）**：
   - 上支路乘 $\cos(\omega_c t)$ 过 LPF 得 $z_1(t) = \frac{1}{2}[f(t)+A]\cos\theta_c$；
   - 下支路乘 $\sin(\omega_c t)$ 过 LPF 得 $z_2(t) = -\frac{1}{2}[f(t)+A]\sin\theta_c$（或乘希尔伯特移相后 $\sin$）；
   - 两路平方相加再开方：$r(t) = \sqrt{z_1^2(t) + z_2^2(t)} = \frac{1}{2}|f(t)+A|$，因题设 $f(t)+A > 0$，直接去绝对值得 $\frac{1}{2}[f(t)+A]$，**完全消除未知相偏 $\theta_c$**！
3. **平方律幅度调制（2026 五）**：
   - $w(t) = [g(t) + \cos(\omega_c t)]^2 = g^2(t) + 2g(t)\cos(\omega_c t) + \frac{1}{2} + \frac{1}{2}\cos(2\omega_c t)$；
   - 频谱带宽分析：$g^2(t)$ 带宽为 **$2\omega_m$**（因为频域卷积宽度相加！）；$2g(t)\cos(\omega_c t)$ 位于 $[\omega_c-\omega_m, \omega_c+\omega_m]$；$\frac{1}{2}\cos(2\omega_c t)$ 位于 $\pm 2\omega_c$；
   - 带通滤波器无混叠提取 $g(t)\cos(\omega_c t)$ 的约束：
     $$2\omega_m < \omega_c - \omega_m \implies \omega_c > 3\omega_m$$
     带通增益 $A = \dfrac{1}{2}$，截止频率满足 $2\omega_m \le \omega_1 \le \omega_c - \omega_m$ 且 $\omega_c + \omega_m \le \omega_2 \le 2\omega_c$。
4. **三次方/高次谐波载波调制（模拟卷 5 七）**：
   - $\cos^3(\omega_c t) = \frac{3}{4}\cos(\omega_c t) + \frac{1}{4}\cos(3\omega_c t)$，含基频 $\omega_c$ 可产生 DSB-SC（增益系数 $k = \frac{3}{4}$）；
   - $\cos^2(\omega_c t) = \frac{1}{2} + \frac{1}{2}\cos(2\omega_c t)$，不含 $\omega_c$ 附近分量，无法在 $\omega_c$ 处提取信号！
5. **希尔伯特变换单边带调制 SSB（2024 四、模拟卷 6 七）**：
   - 希尔伯特变换器：$h_1(t) = \dfrac{1}{\pi t} \leftrightarrow H_1(j\omega) = -j\,\mathrm{sgn}(\omega)$（正频相移 $-\frac{\pi}{2}$，负频相移 $+\frac{\pi}{2}$；特别地，对 $\cos(\omega_0 t)$ 变为 $\sin(\omega_0 t)$）；
   - 上支路 $r_3(t) = \hat{e}(t)\sin(\omega_c t)$ 与下支路 $r_2(t) = e(t)\cos(\omega_c t)$ 相加/相减，在频域中**上边带与下边带恰好一消一加**（逐段画出正负频谱验证最稳，切忌硬背正负号！）。
6. **频分复用（FDM）**：两路载波 $\omega_1 < \omega_2$ 不混叠条件为 $\omega_1 \ge \omega_m$ 且 $\omega_2 - \omega_1 \ge 2\omega_m$；接收端先带通选信道再相干解调+低通滤波。

---

## 3. 抽样定理、带宽运算与欠采样混叠（福大第六题 20 分压轴）

### 3.1 常见运算后的最高角频率与奈奎斯特抽样率速查
设 $f_1(t)$ 最高角频率 $\omega_{m1}$，$f_2(t)$ 最高角频率 $\omega_{m2}$（设 $\omega_{m1} > \omega_{m2}$）：
- **线性叠加 $f_1(t) + f_2(t)$**：最高频率 $\max(\omega_{m1}, \omega_{m2}) = \omega_{m1}$，$\omega_s = 2\omega_{m1}$；
- **时域卷积 $f_1(t) * f_2(t)$**（频域相乘取交集）：最高频率 $\min(\omega_{m1}, \omega_{m2}) = \omega_{m2}$，$\omega_s = 2\omega_{m2}$；
- **时域相乘 $f_1(t) \cdot f_2(t)$**（频域卷积宽度相加）：最高频率 $\omega_{m1} + \omega_{m2}$，$\omega_s = 2(\omega_{m1} + \omega_{m2})$；
- **信号平方 $[f_1(t)]^2$**（2026 六）：最高频率 $2\omega_{m1}$，$\omega_s = 4\omega_{m1}$；
- **尺度变换 $f_1(at)$**：最高频率 $|a|\omega_{m1}$，$\omega_s = 2|a|\omega_{m1}$；
- **时移 $f_1(t-t_0)$ / 微分 $f_1'(t)$**：不改变最高频率，$\omega_s = 2\omega_{m1}$。

### 3.2 三类抽样信号频谱公式
1. **理想冲激串抽样**：$p(t) = \sum_{n=-\infty}^{\infty}\delta(t - nT_s)$，
   $$F_s(j\omega) = \frac{1}{T_s}\sum_{k=-\infty}^{+\infty} F\bigl(j(\omega - k\omega_s)\bigr), \qquad \omega_s = \frac{2\pi}{T_s}$$
   - **无失真恢复滤波器**：增益为 **$T_s$**（抵消 $\frac{1}{T_s}$），截止角频率满足 **$\omega_m \le \omega_c \le \omega_s - \omega_m$**；
   - 若题目给定理想低通截止频率 $\omega_c > \omega_m$ 反求不混叠的最大采样间隔（模拟卷 1 七）：必须保证 $k=1$ 搬移分量的下沿落在 $\omega_c$ 之外，即 $\omega_s - \omega_m \ge \omega_c \implies \omega_s \ge \omega_c + \omega_m$！
2. **周期矩形脉冲自然抽样（2023 五）**：$p(t)$ 为周期 $T_s$、脉宽 $\tau$ 的矩形脉冲串，傅里叶级数系数 $P_k = \frac{\tau}{T_s}\mathrm{Sa}(\frac{k\omega_s\tau}{2})$，则：
   $$F_s(j\omega) = \sum_{k=-\infty}^{+\infty} P_k F\bigl(j(\omega - k\omega_s)\bigr)$$
   基带分量（$k=0$）幅度乘以占空比 $\frac{\tau}{T_s}$，不改变波形形状（无孔径失真），低通增益取 $\frac{T_s}{\tau}$ 即可无失真恢复！
3. **交替正负冲激串抽样（模拟卷 2 七）**：$p(t) = \sum_{n=-\infty}^{\infty}(-1)^n\delta(t - n\Delta) = p_1(t) - p_1(t-\Delta)$（其中 $p_1$ 周期为 $2\Delta$），偶次谐波完全抵消，仅剩**奇次谐波搬移中心 $\omega = \frac{(2m+1)\pi}{\Delta}$**！此时基带 $\omega=0$ 处频谱为空，需先乘 $\Delta\cos(\frac{\pi}{\Delta}t)$ 搬回基带再经低通滤波器恢复。

### 3.3 欠采样（$\omega_s < 2\omega_m$）混叠作图与输出计算规范（2026 六重点）
1. 明确写出 $k=0,\ k=\pm 1,\ k=\pm 2$ 各次搬移后的非零区间端点与单个搬移分量高度（含 $\frac{1}{T_s}$ 系数）；
2. 在重叠区间上将各分量频谱**逐点线性相加**（例如两等斜率三角波重叠叠加变平顶常数，或两矩形重叠叠加高度翻倍）；
3. 若再经理想低通滤波器 $|\omega| \le \omega_c$，先截断得到 $Y(j\omega) = F_s(j\omega)H(j\omega)$，再分解为标准门/三角频谱求逆变换得 $y(t)$，最后用抽样点 $y(nT_s) \stackrel{?}{=} f(nT_s)$（当 $\omega_c = \omega_s/2$ 时必成立）进行自检！
