# MetricaJS

A dependency-free JavaScript econometrics core extracted from 小M经算. Run ordinary least squares (OLS), HC1 robust inference, and instrumental variables (2SLS) locally with Node.js.

小M经算的 JavaScript 计量计算核心。支持普通最小二乘回归、HC1 稳健标准误和工具变量两阶段最小二乘回归，可在本地运行。

## Quick start / 快速运行

[打开网页版 · Launch the web app](https://maverickchou.github.io/metrica-js/)

在网页中点「载入教学示例」，选择 OLS 或 2SLS 后运行回归。也可以直接粘贴带表头的 Excel 区域或 CSV。数据在浏览器内计算。下载仓库后，直接打开 `web/index.html` 即可离线使用。

Load the example or paste a spreadsheet with headers. Select a model and variable roles to fit it in your browser. Open `web/index.html` locally for offline use. After editing the core modules, regenerate the browser bundle with `node scripts/build-web.js`.

From the repository root, using Node.js 18 or later / 在仓库根目录使用 Node.js 18 或更高版本运行：

```sh
node examples/regression.js
node tests/regression.js
```

The example uses deterministic synthetic data. The disturbance enters both the regressor and the outcome. The OLS slope is approximately 3.5833 and the IV slope is 3. The tests compare selected coefficients, standard errors and a chi-square tail probability with analytical reference values.

示例使用固定的模拟数据。扰动项同时进入解释变量和结果变量，OLS 斜率约为 3.5833，工具变量估计为 3。测试使用可手算的参照值，核对系数、标准误和卡方右尾概率。

## Inputs / 输入

- `ols(y, X, names, true)` in `src/ols.js` takes a numeric response vector and predictor rows, adds an intercept, and returns `beta`, `se`, and `seRobust`. 每行是一条观测，传入不含常数列的解释变量矩阵。
- `fitIV(rows, header, roles)` in `src/iv.js` takes numeric rows with aligned column names and roles. Use 1 for the outcome, 2 for endogenous regressors, 3 for controls, and 4 for excluded instruments. 角色编码分别为因变量、内生变量、控制变量和排除工具变量。返回的 `coefficients` 包含系数和标准误。

## Try 小M经算 in WeChat / 在微信中体验

Scan with WeChat to open the official mini program. 使用微信扫描下方小程序码进入小M经算。

<img src="docs/xiaom-wechat.png" alt="小M经算 WeChat mini program code" width="180">

Source code and example code are licensed under MIT. The 小M经算 name, logo and mini program code image are reserved branding assets. MIT 许可适用于源码和示例代码，小M经算名称、标识与小程序码属于保留的品牌素材。
