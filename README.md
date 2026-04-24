# 常微分方程数值求解器

## 项目概述

这是一个用于数学系学生学习常微分方程数值求解方法的交互式Web应用。项目实现了**欧拉法**和**改进欧拉法**两种经典数值方法，并提供了直观的图形界面展示解曲线。

---

## 一、常微分方程数值求解的数学原理

### 1.1 问题背景与基本假设

我们考虑一阶常微分方程初值问题（IVP）：

$$
\begin{cases}
y' = f(x, y) \\
y(x_0) = y_0
\end{cases}
\tag{1}
$$

其中 $f(x, y)$ 是定义在区域 $D = [a, b] \times \mathbb{R}$ 上的二元函数，$(x_0, y_0) \in D$ 是初始条件。

#### 解的存在唯一性定理（Picard-Lindelöf定理）

在讨论数值方法之前，我们必须首先保证原问题存在唯一解。

**定理**：若函数 $f(x, y)$ 满足：
1. **连续性**：$f$ 在区域 $D$ 上连续；
2. **Lipschitz条件**：存在常数 $L > 0$，使得对任意 $(x, y_1), (x, y_2) \in D$，有
   $$
   |f(x, y_1) - f(x, y_2)| \leq L |y_1 - y_2|
   $$

则初值问题 (1) 在区间 $[x_0, x_0 + h]$ 上存在唯一解 $y = y(x)$，其中 $h$ 为足够小的正数。

**注**：Lipschitz条件可以由更易验证的条件推出：若 $\frac{\partial f}{\partial y}$ 在 $D$ 上存在且有界，即存在 $M > 0$ 使得 $|\frac{\partial f}{\partial y}| \leq M$，则 $f$ 关于 $y$ 满足Lipschitz条件，且可取 $L = M$。

---

### 1.2 数值方法的基本概念

#### 1.2.1 离散化与数值解

数值方法的基本思想是**离散化**：将连续的求解区间 $[x_0, X]$ 划分为若干个离散点：

$$
x_0 < x_1 < x_2 < \dots < x_N = X
$$

其中步长（相邻两点的距离）通常取为常数 $h$，即
$$
x_n = x_0 + nh, \quad n = 0, 1, 2, \dots, N
$$

**解析解**：$y(x)$ 是定义在整个区间 $[x_0, X]$ 上的连续函数，满足原方程。

**数值解**：$\{y_n\}_{n=0}^N$ 是在离散点 $x_n$ 上的近似值序列，即
$$
y_n \approx y(x_n), \quad n = 0, 1, 2, \dots, N
$$

#### 1.2.2 单步法的一般形式

欧拉法和改进欧拉法都属于**单步法**，即计算 $y_{n+1}$ 只需要用到前一点的信息 $y_n$。

单步法的一般形式为：
$$
y_{n+1} = y_n + h \cdot \phi(x_n, y_n, h)
\tag{2}
$$

其中 $\phi(x, y, h)$ 称为**增量函数**，不同的数值方法对应不同的增量函数。

---

### 1.3 欧拉法 (Euler Method) - 严谨推导

#### 1.3.1 从泰勒展开导出欧拉法

设 $y = y(x)$ 是初值问题的精确解，且具有连续的二阶导数。将 $y(x_{n+1})$ 在点 $x_n$ 处作泰勒展开：

$$
y(x_{n+1}) = y(x_n + h) = y(x_n) + h y'(x_n) + \frac{h^2}{2!} y''(\xi_n)
\tag{3}
$$

其中 $\xi_n \in (x_n, x_{n+1})$。

根据原方程，$y'(x_n) = f(x_n, y(x_n))$，代入 (3) 得：

$$
y(x_{n+1}) = y(x_n) + h f(x_n, y(x_n)) + \frac{h^2}{2} y''(\xi_n)
\tag{4}
$$

**欧拉法**的思想是：**忽略泰勒展开中的高阶小项**，即舍去 (4) 式中的 $\frac{h^2}{2} y''(\xi_n)$ 项，得到递推公式。

#### 1.3.2 欧拉法的递推公式

$$
\begin{cases}
x_{n+1} = x_n + h \\
y_{n+1} = y_n + h \cdot f(x_n, y_n)
\end{cases}
\tag{5}
$$

其中 $y_0$ 由初始条件给定。

**对比**：与精确展开式 (4) 相比，欧拉法相当于用
$$
y_{n+1} = y_n + h f(x_n, y_n)
$$
来近似
$$
y(x_{n+1}) = y(x_n) + h f(x_n, y(x_n)) + \frac{h^2}{2} y''(\xi_n)
$$

#### 1.3.3 几何意义

欧拉法的几何意义非常直观：

- 在点 $(x_n, y(x_n))$ 处，积分曲线 $y = y(x)$ 的切线斜率为 $y'(x_n) = f(x_n, y(x_n))$
- 欧拉法用这条**切线**在区间 $[x_n, x_{n+1}]$ 上的线性函数来近似积分曲线
- 从几何上看，这相当于用一条**折线**来近似连续的积分曲线，因此欧拉法也称为**欧拉折线法**

#### 1.3.4 截断误差的严格定义

为了分析数值方法的精度，我们需要引入**截断误差**的概念。

**定义1（局部截断误差）**：假设在第 $n$ 步计算是精确的，即 $y_n = y(x_n)$，则用数值方法计算得到的 $y_{n+1}$ 与精确值 $y(x_{n+1})$ 之差称为**局部截断误差**，记为 $T_{n+1}$：

$$
T_{n+1} = y(x_{n+1}) - \left[ y(x_n) + h \phi(x_n, y(x_n), h) \right]
\tag{6}
$$

**"局部"的含义**：假设前面所有步骤都没有误差，只考虑当前一步的误差。

**定义2（方法的阶）**：若某数值方法的局部截断误差满足
$$
T_{n+1} = O(h^{p+1})
$$
则称该方法为 **$p$ 阶方法**。

**重要注记**：
- 局部截断误差的阶是 $O(h^{p+1})$，但方法的阶是 $p$ 阶
- 这是因为局部截断误差是**每一步**的误差，而全局误差是这些误差的累积

#### 1.3.5 欧拉法的局部截断误差分析

现在我们来严格推导欧拉法的局部截断误差。

对于欧拉法，增量函数为 $\phi(x, y, h) = f(x, y)$。

根据定义 (6)，局部截断误差为：

$$
T_{n+1} = y(x_{n+1}) - \left[ y(x_n) + h f(x_n, y(x_n)) \right]
\tag{7}
$$

利用泰勒展开式 (4)：

$$
y(x_{n+1}) = y(x_n) + h f(x_n, y(x_n)) + \frac{h^2}{2} y''(\xi_n)
$$

代入 (7) 式得：

$$
T_{n+1} = \frac{h^2}{2} y''(\xi_n), \quad \xi_n \in (x_n, x_{n+1})
\tag{8}
$$

这就是欧拉法局部截断误差的精确表达式。

**结论**：
- 欧拉法的局部截断误差为 $T_{n+1} = O(h^2)$
- 根据定义，欧拉法是**一阶方法**

**物理解释**：
- 每向前推进一个步长 $h$，局部截断误差约为 $O(h^2)$
- 若 $y''(x)$ 在区间 $[x_0, X]$ 上有界，即存在 $M_2 > 0$ 使得 $|y''(x)| \leq M_2$，则
  $$
  |T_{n+1}| \leq \frac{M_2}{2} h^2
  $$

#### 1.3.6 全局截断误差与收敛性

**定义3（全局截断误差）**：设 $y(x_n)$ 是精确解在 $x_n$ 处的值，$y_n$ 是数值方法得到的近似值，则
$$
e_n = y(x_n) - y_n
$$
称为**全局截断误差**。

**定义4（收敛性）**：若对于固定的 $x = x_0 + nh$，当 $h \to 0$（同时 $n \to \infty$）时，有
$$
\lim_{h \to 0} y_n = y(x)
$$
则称该数值方法是**收敛的**。

**收敛性定理**：若单步法 $y_{n+1} = y_n + h \phi(x_n, y_n, h)$ 满足：
1. 方法是 $p$ 阶的（局部截断误差为 $O(h^{p+1})$）；
2. 增量函数 $\phi(x, y, h)$ 关于 $y$ 满足Lipschitz条件，即存在 $L > 0$，使得
   $$
   |\phi(x, y_1, h) - \phi(x, y_2, h)| \leq L |y_1 - y_2|
   $$

则方法是收敛的，且全局截断误差为 $e_n = O(h^p)$。

**对欧拉法应用收敛性定理**：

对于欧拉法，$\phi(x, y, h) = f(x, y)$。

1. **阶数**：欧拉法是一阶方法（$p = 1$）
2. **Lipschitz条件**：若 $f$ 关于 $y$ 满足Lipschitz条件（常数为 $L$），则 $\phi = f$ 自然满足

因此，欧拉法是收敛的，且**全局截断误差为 $O(h)$**。

**全局误差的具体估计**：

可以证明，若 $|y''(x)| \leq M_2$ 对所有 $x \in [x_0, X]$ 成立，则全局截断误差满足：

$$
|e_n| \leq \frac{h M_2}{2L} \left[ e^{L(x_n - x_0)} - 1 \right]
\tag{9}
$$

**重要观察**：
- 全局误差是 $O(h)$，与方法的阶数一致
- 误差包含一个指数增长因子 $e^{L(x_n - x_0)}$，这意味着：
  - 在求解区间不长时，误差可以有效控制
  - 当 $x_n$ 很大时（"无穷远处"），误差可能指数增长
  - 这也解释了为什么不能指望数值方法在任意大的区间上保持高精度

---

### 1.4 改进欧拉法 (Improved Euler Method) - 严谨推导

#### 1.4.1 梯形公式与预测-校正思想

改进欧拉法的思想来源于**数值积分**。让我们从另一个角度重新审视原方程。

对原方程 $y' = f(x, y)$ 在区间 $[x_n, x_{n+1}]$ 上积分：

$$
\int_{x_n}^{x_{n+1}} y'(x) dx = \int_{x_n}^{x_{n+1}} f(x, y(x)) dx
$$

左边利用牛顿-莱布尼茨公式：

$$
y(x_{n+1}) - y(x_n) = \int_{x_n}^{x_{n+1}} f(x, y(x)) dx
\tag{10}
$$

这是一个**精确的等式**。数值方法的本质就是用不同的数值积分公式来近似右边的积分。

- **欧拉法**：用**左矩形公式**近似积分
  $$
  \int_{x_n}^{x_{n+1}} f(x, y(x)) dx \approx h f(x_n, y(x_n))
  $$

- **梯形公式**：用**梯形公式**近似积分
  $$
  \int_{x_n}^{x_{n+1}} f(x, y(x)) dx \approx \frac{h}{2} \left[ f(x_n, y(x_n)) + f(x_{n+1}, y(x_{n+1})) \right]
  $$

梯形公式的数值积分误差为 $O(h^3)$，比左矩形公式的 $O(h^2)$ 高一阶。

**问题**：梯形公式是**隐式的**，因为右边包含未知量 $y(x_{n+1})$：

$$
y_{n+1} = y_n + \frac{h}{2} \left[ f(x_n, y_n) + f(x_{n+1}, y_{n+1}) \right]
\tag{11}
$$

这是一个关于 $y_{n+1}$ 的方程，通常需要迭代求解。

**改进欧拉法（预测-校正法）**的思想：
1. **预测步**：先用显式的欧拉法计算一个预测值 $\overline{y}_{n+1}$
2. **校正步**：将预测值代入梯形公式的右端，得到校正值 $y_{n+1}$

这样既避免了隐式方程的迭代求解，又保留了梯形公式的高精度。

#### 1.4.2 改进欧拉法的递推公式

**预测步**（欧拉法）：
$$
\overline{y}_{n+1} = y_n + h \cdot f(x_n, y_n)
\tag{12}
$$

**校正步**（梯形公式）：
$$
y_{n+1} = y_n + \frac{h}{2} \left[ f(x_n, y_n) + f(x_{n+1}, \overline{y}_{n+1}) \right]
\tag{13}
$$

合并写成紧凑形式：
$$
\begin{cases}
x_{n+1} = x_n + h \\
k_1 = f(x_n, y_n) \\
k_2 = f(x_n + h, y_n + h \cdot k_1) \\
y_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)
\end{cases}
\tag{14}
$$

其中 $k_1$ 是点 $(x_n, y_n)$ 处的斜率，$k_2$ 是预测点 $(x_{n+1}, \overline{y}_{n+1})$ 处的斜率。

#### 1.4.3 改进欧拉法的局部截断误差分析

现在我们严格推导改进欧拉法的局部截断误差。

首先，写出增量函数。对于改进欧拉法：

$$
\phi(x, y, h) = \frac{1}{2} \left[ f(x, y) + f(x + h, y + h f(x, y)) \right]
\tag{15}
$$

局部截断误差定义为：

$$
T_{n+1} = y(x_{n+1}) - \left[ y(x_n) + h \phi(x_n, y(x_n), h) \right]
\tag{16}
$$

为了计算这个误差，我们需要做**二元泰勒展开**。

**第一步**：展开 $y(x_{n+1})$

$$
y(x_{n+1}) = y(x_n) + h y'(x_n) + \frac{h^2}{2} y''(x_n) + \frac{h^3}{6} y'''(\xi_n)
\tag{17}
$$

其中 $\xi_n \in (x_n, x_{n+1})$。

**第二步**：展开 $f(x_n + h, y(x_n) + h f(x_n, y(x_n)))$

利用二元函数的泰勒展开公式，将 $f(x + h, y + k)$ 在 $(x, y)$ 处展开：

$$
f(x + h, y + k) = f(x, y) + h f_x(x, y) + k f_y(x, y) + \frac{1}{2} \left( h^2 f_{xx} + 2hk f_{xy} + k^2 f_{yy} \right) + \dots
$$

在我们的情况中，$k = h f(x_n, y(x_n))$，因此：

$$
\begin{aligned}
&f(x_n + h, y(x_n) + h f(x_n, y(x_n))) \\
&= f(x_n, y(x_n)) + h f_x(x_n, y(x_n)) + h f(x_n, y(x_n)) \cdot f_y(x_n, y(x_n)) + O(h^2)
\end{aligned}
\tag{18}
$$

**第三步**：计算增量函数 $\phi$

$$
\begin{aligned}
\phi(x_n, y(x_n), h) &= \frac{1}{2} \left[ f(x_n, y(x_n)) + f(x_n + h, y(x_n) + h f(x_n, y(x_n))) \right] \\
&= \frac{1}{2} f(x_n, y(x_n)) + \frac{1}{2} \left[ f(x_n, y(x_n)) + h f_x + h f f_y + O(h^2) \right] \\
&= f(x_n, y(x_n)) + \frac{h}{2} \left( f_x + f f_y \right) + O(h^2)
\end{aligned}
\tag{19}
$$

**第四步**：与 $y'(x_{n+1})$ 的泰勒展开比较

注意到原方程 $y'(x) = f(x, y(x))$，我们可以计算 $y''(x)$：

$$
y''(x) = \frac{d}{dx} f(x, y(x)) = f_x(x, y(x)) + f_y(x, y(x)) \cdot y'(x) = f_x + f f_y
\tag{20}
$$

这正是 (19) 式中 $h/2$ 的系数！

因此，(19) 式可以改写为：

$$
\phi(x_n, y(x_n), h) = y'(x_n) + \frac{h}{2} y''(x_n) + O(h^2)
\tag{21}
$$

**第五步**：计算局部截断误差

$$
\begin{aligned}
y(x_n) + h \phi(x_n, y(x_n), h) &= y(x_n) + h \left[ y'(x_n) + \frac{h}{2} y''(x_n) + O(h^2) \right] \\
&= y(x_n) + h y'(x_n) + \frac{h^2}{2} y''(x_n) + O(h^3)
\end{aligned}
\tag{22}
$$

与 (17) 式的 $y(x_{n+1})$ 比较：

$$
y(x_{n+1}) = y(x_n) + h y'(x_n) + \frac{h^2}{2} y''(x_n) + \frac{h^3}{6} y'''(\xi_n)
$$

因此，局部截断误差为：

$$
T_{n+1} = y(x_{n+1}) - \left[ y(x_n) + h \phi(\dots) \right] = \frac{h^3}{6} y'''(\xi_n) - O(h^3) = O(h^3)
\tag{23}
$$

**结论**：
- 改进欧拉法的局部截断误差为 $T_{n+1} = O(h^3)$
- 根据定义，改进欧拉法是**二阶方法**

**更精确的估计**：

可以证明，若 $y'''(x)$ 在区间上有界，即 $|y'''(x)| \leq M_3$，则

$$
|T_{n+1}| \leq \frac{M_3}{12} h^3
\tag{24}
$$

（实际系数取决于具体的展开细节，但阶数确为 $O(h^3)$）

#### 1.4.4 改进欧拉法的收敛性

应用收敛性定理：

对于改进欧拉法，增量函数为：

$$
\phi(x, y, h) = \frac{1}{2} \left[ f(x, y) + f(x + h, y + h f(x, y)) \right]
$$

1. **阶数**：改进欧拉法是二阶方法（$p = 2$）

2. **Lipschitz条件**：若 $f$ 关于 $y$ 满足Lipschitz条件（常数为 $L$），则可以证明 $\phi$ 也满足Lipschitz条件。事实上：

$$
\begin{aligned}
|\phi(x, y_1, h) - \phi(x, y_2, h)| &= \frac{1}{2} \left| [f(x, y_1) - f(x, y_2)] + [f(x + h, y_1 + h f(x, y_1)) - f(x + h, y_2 + h f(x, y_2))] \right| \\
&\leq \frac{L}{2} |y_1 - y_2| + \frac{L}{2} \left| (y_1 - y_2) + h [f(x, y_1) - f(x, y_2)] \right| \\
&\leq \frac{L}{2} |y_1 - y_2| + \frac{L}{2} \left[ |y_1 - y_2| + h L |y_1 - y_2| \right] \\
&= L \left( 1 + \frac{h L}{2} \right) |y_1 - y_2|
\end{aligned}
$$

当 $h$ 足够小时，这是一个Lipschitz常数。

因此，改进欧拉法是收敛的，且**全局截断误差为 $O(h^2)$**。

---

### 1.5 稳定性的概念

#### 1.5.1 为什么需要稳定性？

我们已经讨论了收敛性：当 $h \to 0$ 时，数值解收敛到精确解。

但在实际计算中，$h$ 不能任意小（受计算量限制），而且每一步计算都可能存在**舍入误差**。

**稳定性**关注的问题是：在计算过程中，某一步产生的误差（如舍入误差）会不会在后续计算中被放大？

#### 1.5.2 绝对稳定性

为了研究稳定性，通常使用**试验方程**：

$$
y' = \lambda y
\tag{25}
$$

其中 $\lambda$ 是复常数。这个方程的精确解是 $y(x) = y_0 e^{\lambda x}$。

**选择试验方程的原因**：
- 形式简单，便于分析
- 一般的线性方程可以通过特征值分析转化为这种形式
- 是非线性方程局部线性化后的标准形式

**定义5（绝对稳定性）**：对于给定的步长 $h$，如果用某数值方法求解试验方程 $y' = \lambda y$ 时，产生的误差不会增长，则称该方法对 $\bar{h} = \lambda h$ 是**绝对稳定的**。

所有使方法绝对稳定的 $\bar{h}$ 的集合称为**绝对稳定区间**。

#### 1.5.3 欧拉法的绝对稳定性

将欧拉法应用于试验方程 $y' = \lambda y$：

$$
y_{n+1} = y_n + h f(x_n, y_n) = y_n + h \lambda y_n = (1 + \lambda h) y_n
\tag{26}
$$

递推得：

$$
y_n = (1 + \lambda h)^n y_0
\tag{27}
$$

精确解为 $y(x_n) = y_0 e^{\lambda x_n} = y_0 e^{\lambda nh} = y_0 (e^{\lambda h})^n$。

**误差分析**：设初始误差为 $e_0 = y_0 - \tilde{y}_0$，则第 $n$ 步的误差为：

$$
e_n = y_n - \tilde{y}_n = (1 + \lambda h)^n e_0
\tag{28}
$$

为了使误差不增长，需要：

$$
|1 + \lambda h| \leq 1
\tag{29}
$$

**实特征值情形**（$\lambda$ 为实数）：

若 $\lambda < 0$（对应衰减解），则条件变为：

$$
-1 \leq 1 + \lambda h \leq 1 \implies -2 \leq \lambda h \leq 0
$$

由于 $\lambda < 0, h > 0$，故 $\lambda h < 0$，因此绝对稳定区间为：

$$
\lambda h \in (-2, 0) \quad \text{或等价地} \quad h < \frac{2}{|\lambda|}
\tag{30}
$$

**物理解释**：
- 对于衰减解（$\lambda < 0$），欧拉法是**条件稳定**的
- 步长 $h$ 必须足够小，满足 $h < 2/|\lambda|$，否则误差会指数增长
- 当 $|\lambda|$ 很大时（所谓的"刚性问题"），这个条件对 $h$ 的限制非常严格

#### 1.5.4 改进欧拉法的绝对稳定性

将改进欧拉法应用于试验方程 $y' = \lambda y$：

预测步：$\overline{y}_{n+1} = y_n + h \lambda y_n = (1 + \lambda h) y_n$

校正步：
$$
\begin{aligned}
y_{n+1} &= y_n + \frac{h}{2} \left[ f(x_n, y_n) + f(x_{n+1}, \overline{y}_{n+1}) \right] \\
&= y_n + \frac{h}{2} \left[ \lambda y_n + \lambda \overline{y}_{n+1} \right] \\
&= y_n + \frac{\lambda h}{2} \left[ y_n + (1 + \lambda h) y_n \right] \\
&= \left[ 1 + \lambda h + \frac{(\lambda h)^2}{2} \right] y_n
\end{aligned}
\tag{31}
$$

因此，递推关系为：

$$
y_{n+1} = \left( 1 + \bar{h} + \frac{\bar{h}^2}{2} \right) y_n, \quad \text{其中} \quad \bar{h} = \lambda h
\tag{32}
$$

**绝对稳定条件**：

$$
\left| 1 + \bar{h} + \frac{\bar{h}^2}{2} \right| \leq 1
\tag{33}
$$

**实特征值情形**（$\lambda < 0$，即 $\bar{h} < 0$）：

解不等式 $-1 \leq 1 + \bar{h} + \frac{\bar{h}^2}{2} \leq 1$。

右边不等式 $1 + \bar{h} + \frac{\bar{h}^2}{2} \leq 1$ 化简为 $\bar{h} + \frac{\bar{h}^2}{2} \leq 0$，即 $\bar{h}(1 + \frac{\bar{h}}{2}) \leq 0$。

由于 $\bar{h} < 0$，需要 $1 + \frac{\bar{h}}{2} \geq 0$，即 $\bar{h} \geq -2$。

左边不等式 $-1 \leq 1 + \bar{h} + \frac{\bar{h}^2}{2}$ 化简为 $\frac{\bar{h}^2}{2} + \bar{h} + 2 \geq 0$，这个二次式恒正。

因此，改进欧拉法的绝对稳定区间为：

$$
\lambda h \in (-2, 0) \quad \text{或等价地} \quad h < \frac{2}{|\lambda|}
\tag{34}
$$

**结论**：改进欧拉法与欧拉法具有相同的实值绝对稳定区间。

---

### 1.6 两种方法的系统比较

| 特性 | 欧拉法 | 改进欧拉法 |
|------|--------|-----------|
| **基本公式** | $y_{n+1} = y_n + h f(x_n, y_n)$ | $y_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)$ |
| **显式/隐式** | 显式 | 显式（预测-校正） |
| **局部截断误差** | $T_{n+1} = \frac{h^2}{2} y''(\xi_n) = O(h^2)$ | $T_{n+1} = O(h^3)$ |
| **方法的阶** | 一阶 $p = 1$ | 二阶 $p = 2$ |
| **全局截断误差** | $O(h)$ | $O(h^2)$ |
| **每步计算 $f$ 的次数** | 1次 | 2次 |
| **绝对稳定区间（实值）** | $(-2, 0)$ | $(-2, 0)$ |
| **实现难度** | 最简单 | 较简单 |
| **精度** | 低 | 中 |
| **适用场景** | 教学演示、粗略计算 | 一般实际计算 |

#### 关于"无穷远处"逼近的重要说明

从误差估计式 (9) 可以看出，全局截断误差包含指数增长因子 $e^{L(x_n - x_0)}$。这意味着：

**收敛性是有限区间上的概念**：
- 收敛性定理保证的是：**对于固定的 $x$**，当 $h \to 0$ 时，$y_n \to y(x)$
- 这并不意味着可以用固定的 $h$ 在任意大的区间 $[x_0, \infty)$ 上保持精度

**实际计算中的限制**：
- 在有限区间 $[x_0, X]$ 上，可以通过减小步长 $h$ 来控制误差
- 当求解区间很长时，误差可能指数增长
- 对于长时间积分问题（如天体力学计算），需要特殊的数值方法（如辛几何方法）

**本项目的适用范围**：
- 本项目实现的欧拉法和改进欧拉法适合在**有限区间**上进行演示和教学
- 不适合求解区间过长或 $f$ 关于 $y$ 的Lipschitz常数 $L$ 很大的问题

---

## 二、项目的代码逻辑实现

### 2.1 项目结构

```
ode/
├── index.html    # 主页面（包含HTML、CSS、JavaScript）
├── server.js     # 本地HTTP服务器
└── readme.md     # 本文档
```

项目采用纯前端技术实现，无需额外依赖，直接在浏览器中打开即可运行。

---

### 2.2 核心类设计

项目采用面向对象的设计思想，将功能划分为四个核心类：

1. **MathExpressionParser** - 数学表达式解析器
2. **NumericalMethods** - 数值方法实现
3. **GraphPlotter** - 图形绘制器
4. **ODESolver** - 主控制器

---

### 2.3 数学表达式解析器 (MathExpressionParser)

**位置**：`index.html` 第 799-842 行

#### 功能

将用户输入的数学表达式（如 `x + y`、`sin(x) * y`）转换为可执行的JavaScript函数。

#### 核心实现

```javascript
class MathExpressionParser {
    // 表达式转换规则
    const replacements = [
        [/sin\(/g, 'Math.sin('],
        [/cos\(/g, 'Math.cos('],
        [/log\(/g, 'Math.log('],
        [/sqrt\(/g, 'Math.sqrt('],
        [/π/gi, 'Math.PI'],
        [/e(?![a-zA-Z])/g, 'Math.E'],
        [/\^/g, '**']  // 支持 ^ 表示幂运算
    ];
    
    // 创建可执行函数
    static createFunction(expression) {
        const parsed = this.parse(expression);
        return new Function('x', 'y', `return ${parsed};`);
    }
}
```

#### 设计思想

- 使用**正则表达式替换**将数学符号映射到JavaScript内置函数
- 使用 `new Function()` 动态创建函数对象
- 提供 `validate()` 方法验证表达式合法性

---

### 2.4 数值方法实现 (NumericalMethods)

**位置**：`index.html` 第 844-883 行

这是项目的**核心算法部分**，实现了欧拉法和改进欧拉法。

#### 2.4.1 欧拉法实现

```javascript
static euler(f, x0, y0, xEnd, h) {
    const results = [];
    let x = x0;
    let y = y0;
    let n = 0;
    
    results.push({ n, x, y });  // 保存初始点
    
    while (x < xEnd - h/2) {
        y += h * f(x, y);      // 核心公式：y_{n+1} = y_n + h·f(x_n, y_n)
        x += h;
        n++;
        results.push({ n, x, y });
    }
    
    return results;
}
```

**关键点**：
- 使用 `while (x < xEnd - h/2)` 而非 `x <= xEnd` 避免浮点数精度问题
- 每步只计算一次 $f(x, y)$
- 结果以数组形式返回，包含每个点的序号、x值和y值

#### 2.4.2 改进欧拉法实现

```javascript
static improvedEuler(f, x0, y0, xEnd, h) {
    const results = [];
    let x = x0;
    let y = y0;
    let n = 0;
    
    results.push({ n, x, y });
    
    while (x < xEnd - h/2) {
        const k1 = f(x, y);                    // 预测斜率
        const k2 = f(x + h, y + h * k1);      // 校正斜率
        y += h * (k1 + k2) / 2;                // 取平均
        x += h;
        n++;
        results.push({ n, x, y });
    }
    
    return results;
}
```

**关键点**：
- 每步计算两个斜率 $k_1$ 和 $k_2$
- 使用平均值 `(k1 + k2) / 2` 提高精度
- 与欧拉法保持相同的接口设计

---

### 2.5 图形绘制器 (GraphPlotter)

**位置**：`index.html` 第 885-1174 行

#### 功能

使用HTML5 Canvas API绘制数值解曲线，包括：
- 坐标系和网格线
- 数值解曲线
- 数据点标记
- 坐标轴标签和刻度

#### 核心绘制流程

```javascript
plot(data, equationText, methodText) {
    this.clear();                              // 清空画布
    
    const bounds = this.calculateBounds(data); // 计算数据范围
    
    this.ctx.fillStyle = '#fafafa';
    this.ctx.fillRect(0, 0, this.canvas.width, this.canvas.height);
    
    this.drawGrid(minX, maxX, minY, maxY);   // 绘制网格
    this.drawAxes(minX, maxX, minY, maxY);   // 绘制坐标轴
    this.plotCurve(data, this.dataColor);     // 绘制曲线
    this.drawTitle(equationText, methodText); // 绘制标题
}
```

#### 坐标转换

将数学坐标转换为画布像素坐标是绘图的关键：

```javascript
// 数学坐标 -> 画布坐标
const plotWidth = this.canvas.width - this.padding.left - this.padding.right;
const plotHeight = this.canvas.height - this.padding.top - this.padding.bottom;

const x = this.padding.left + ((data[i].x - minX) / (maxX - minX)) * plotWidth;
const y = this.canvas.height - this.padding.bottom - ((data[i].y - minY) / (maxY - minY)) * plotHeight;
```

**注意**：Canvas的y轴向下为正，所以需要反向计算。

---

### 2.6 主控制器 (ODESolver)

**位置**：`index.html` 第 1176-1387 行

#### 功能

协调各个组件，处理用户交互，是整个应用的"大脑"。

#### 核心流程

```
用户点击"计算"按钮
    ↓
validateInputs() 验证输入合法性
    ↓
MathExpressionParser.createFunction() 创建函数
    ↓
NumericalMethods.euler() 或 improvedEuler() 计算数值解
    ↓
GraphPlotter.plot() 绘制曲线
    ↓
displayTable() 显示数值表格
```

#### 输入验证

控制器包含完善的输入验证逻辑：

```javascript
validateInputs() {
    // 检查函数表达式
    const validation = MathExpressionParser.validate(functionInput);
    if (!validation.valid) {
        return { valid: false, error: `函数表达式无效: ${validation.error}` };
    }
    
    // 检查数值范围
    if (xEnd <= xStart) {
        return { valid: false, error: '区间终点必须大于区间起点' };
    }
    
    if (x0 < xStart || x0 > xEnd) {
        return { valid: false, error: '初始点 x₀ 必须在求解区间内' };
    }
    
    // ... 更多验证
}
```

---

### 2.7 服务器 (server.js)

**位置**：`server.js` 第 1-46 行

#### 功能

一个简单的Node.js HTTP服务器，用于在本地提供静态文件服务。

```javascript
const server = http.createServer((req, res) => {
    let filePath = '.' + req.url;
    if (filePath === './') {
        filePath = './index.html';
    }
    
    // 根据文件扩展名设置MIME类型
    const contentType = MIME_TYPES[extname] || 'application/octet-stream';
    
    // 读取并返回文件
    fs.readFile(filePath, (error, content) => {
        // ... 错误处理
        res.writeHead(200, { 'Content-Type': contentType });
        res.end(content, 'utf-8');
    });
});
```

---

## 三、使用方法

### 3.1 直接运行

直接用浏览器打开 `index.html` 文件即可使用。

### 3.2 使用本地服务器（推荐）

```bash
# 安装Node.js（如未安装）
# 然后运行：
node server.js

# 在浏览器中访问 http://localhost:3000/
```

### 3.3 参数说明

| 参数 | 说明 | 示例 |
|------|------|------|
| 微分方程 | $y' = f(x, y)$ 的右侧表达式 | `x + y` |
| 初始条件 $(x_0, y_0)$ | 初始点坐标 | $x_0=0, y_0=1$ |
| 求解区间 $[x_0, x_n]$ | 计算的x值范围 | $[0, 2]$ |
| 步长 $h$ | 相邻点之间的间隔 | $0.2$ |
| 数值方法 | 欧拉法 或 改进欧拉法 | 欧拉法 |

---

## 四、教学建议

### 4.1 课堂演示建议

1. **基础演示**：使用默认参数 $y' = x + y, y(0) = 1$，分别用两种方法计算，观察曲线差异

2. **步长影响**：保持其他参数不变，逐步改变步长 $h$（如 $0.5 \to 0.2 \to 0.1 \to 0.05$），观察：
   - 计算点数的变化
   - 曲线的平滑程度
   - 精度的改善

3. **方法对比**：选择一个有解析解的方程（如 $y' = y, y(0) = 1$，解析解为 $y = e^x$），让学生：
   - 用小步长的改进欧拉法作为"精确解"
   - 比较欧拉法和改进欧拉法的误差
   - 验证二阶方法的收敛速度更快

### 4.2 实验题目

1. **误差分析**：对 $y' = y, y(0) = 1$，取 $h = 0.1, 0.05, 0.025$，分别用两种方法计算 $x=1$ 处的值，与解析解 $e \approx 2.71828$ 比较，分析：
   - 欧拉法：$h$ 减半，误差是否约减半？
   - 改进欧拉法：$h$ 减半，误差是否约减为 1/4？

2. **稳定性测试**：考虑方程 $y' = -100y, y(0) = 1$，解析解为 $y = e^{-100x}$。尝试不同步长：
   - $h = 0.01$：观察结果
   - $h = 0.02$：观察结果（可能出现不稳定）
   - 思考：为什么会出现振荡？

---

## 五、扩展思路

对于学有余力的学生，可以考虑以下扩展：

1. **实现龙格-库塔四阶方法 (RK4)**：
   $$
   \begin{cases}
   k_1 = hf(x_n, y_n) \\
   k_2 = hf(x_n + h/2, y_n + k_1/2) \\
   k_3 = hf(x_n + h/2, y_n + k_2/2) \\
   k_4 = hf(x_n + h, y_n + k_3) \\
   y_{n+1} = y_n + \frac{1}{6}(k_1 + 2k_2 + 2k_3 + k_4)
   \end{cases}
   $$

2. **添加精确解对比**：允许用户输入解析解表达式，在图中同时绘制数值解和精确解，直观显示误差。

3. **自适应步长**：实现根据误差自动调整步长的算法，在解变化剧烈处用小步长，平缓处用大步长。

4. **方程组求解**：扩展到一阶方程组的求解，如洛伦兹吸引子等混沌系统。

---

## 六、技术栈

- **前端**：HTML5, CSS3, JavaScript (ES6+)
- **样式**：Tailwind CSS (CDN)
- **绘图**：HTML5 Canvas API
- **服务器**：Node.js 内置 http 模块

---

## 七、注意事项

1. **浮点数精度**：代码中使用 `x < xEnd - h/2` 而非 `x <= xEnd` 来避免浮点数比较的精度问题。

2. **表达式安全**：使用 `new Function()` 动态执行用户输入的表达式，在教学环境中是安全的，但在生产环境需注意安全风险。

3. **浏览器兼容性**：使用了较新的JavaScript语法（箭头函数、class等），建议使用现代浏览器（Chrome、Firefox、Edge）。

---

*本项目专为数学系常微分方程课程设计，旨在通过交互式编程帮助学生理解数值方法的本质。*
