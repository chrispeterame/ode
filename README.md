# 常微分方程数值求解器

## 项目概述

这是一个用于数学系学生学习常微分方程数值求解方法的交互式Web应用。项目实现了**欧拉法**和**改进欧拉法**两种经典数值方法，并提供了直观的图形界面展示解曲线。

---

## 一、常微分方程数值求解的数学原理

### 1.1 问题背景

我们考虑一阶常微分方程初值问题：

$$
\begin{cases}
y' = f(x, y) \\
y(x_0) = y_0
\end{cases}
$$

其中 $f(x, y)$ 是给定的函数，$(x_0, y_0)$ 是初始条件。

**解析解**：通过数学推导直接得到 $y = y(x)$ 的表达式。

**数值解**：通过数值方法计算一系列离散点 $x_0, x_1, x_2, \dots, x_n$ 上的近似值 $y_0, y_1, y_2, \dots, y_n$。

---

### 1.2 欧拉法 (Euler Method)

#### 基本思想

欧拉法是最简单的数值方法，其核心思想是用**前向差分**近似导数：

$$
y'(x) \approx \frac{y(x+h) - y(x)}{h}
$$

代入原方程 $y' = f(x, y)$，得到：

$$
\frac{y_{n+1} - y_n}{h} \approx f(x_n, y_n)
$$

#### 递推公式

$$
\begin{cases}
x_{n+1} = x_n + h \\
y_{n+1} = y_n + h \cdot f(x_n, y_n)
\end{cases}
$$

其中 $h$ 为步长，$n = 0, 1, 2, \dots$

#### 几何意义

欧拉法的几何意义是用**切线**近似积分曲线。在点 $(x_n, y_n)$ 处，积分曲线的切线斜率为 $f(x_n, y_n)$，我们沿着切线前进一个步长 $h$，到达点 $(x_{n+1}, y_{n+1})$，以此类推。

#### 局部截断误差

欧拉法是**一阶方法**，其局部截断误差为 $O(h^2)$，全局截断误差为 $O(h)$。这意味着：
- 步长 $h$ 减半，误差约减半
- 方法简单但精度较低

---

### 1.3 改进欧拉法 (Improved Euler Method)

#### 基本思想

改进欧拉法（又称预测-校正法）是对欧拉法的改进，采用**梯形公式**的思想，用两个斜率的平均值来提高精度。

#### 递推公式

改进欧拉法分为两步：

**预测步**（用欧拉法得到预测值）：
$$
\overline{y}_{n+1} = y_n + h \cdot f(x_n, y_n)
$$

**校正步**（用预测值计算另一个斜率，取平均）：
$$
y_{n+1} = y_n + \frac{h}{2} \left[ f(x_n, y_n) + f(x_{n+1}, \overline{y}_{n+1}) \right]
$$

完整形式：
$$
\begin{cases}
x_{n+1} = x_n + h \\
k_1 = f(x_n, y_n) \\
k_2 = f(x_n + h, y_n + h \cdot k_1) \\
y_{n+1} = y_n + \frac{h}{2}(k_1 + k_2)
\end{cases}
$$

#### 几何意义

改进欧拉法用两个点的斜率的**平均值**来近似，相当于用**割线**来近似积分曲线，比欧拉法的单纯切线近似更准确。

#### 局部截断误差

改进欧拉法是**二阶方法**，其局部截断误差为 $O(h^3)$，全局截断误差为 $O(h^2)$。这意味着：
- 步长 $h$ 减半，误差约减为原来的 1/4
- 精度比欧拉法显著提高

---

### 1.4 两种方法的比较

| 特性 | 欧拉法 | 改进欧拉法 |
|------|--------|-----------|
| 阶数 | 一阶 $O(h)$ | 二阶 $O(h^2)$ |
| 计算量 | 每次迭代计算1次 $f$ | 每次迭代计算2次 $f$ |
| 精度 | 较低 | 较高 |
| 实现难度 | 简单 | 稍复杂 |
| 适用场景 | 教学演示、精度要求不高 | 实际计算、精度要求较高 |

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
