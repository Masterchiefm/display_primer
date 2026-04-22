# display_primer

局部序列比对与引物结合可视化工具，基于 Smith-Waterman 算法将引物序列比对到目标序列上，并以文本和 HTML 两种方式展示比对结果。

## 功能

- **Smith-Waterman 局部比对**：支持仿射罚分（affine gap penalty），精确找到引物与目标序列的最优局部匹配
- **终端文本可视化**：在命令行输出标准比对和技术比对两种视图，标注插入、错配、缺口等区域
- **HTML 可视化**：
  - `BioSequence Alignment Viewer.html` — 比对结果交互式查看器
  - `primer_viewer.html` — 引物与序列结合示意图

## 文件说明

| 文件 | 说明 |
|------|------|
| `local_align.py` | 核心比对脚本，实现 Smith-Waterman 算法及终端可视化 |
| `BioSequence Alignment Viewer.html` | 比对结果 HTML 查看器 |
| `primer_viewer.html` | 引物结合示意图 HTML 页面 |

## 使用方法

### 环境要求

- Python 3.x
- NumPy

### 运行比对

```bash
pip install numpy
python local_align.py
```

脚本将输出比对得分、比对位置、一致性统计以及可视化比对结果。

### 打分参数

脚本内置默认打分参数，可在 `local_align.py` 中修改：

| 参数 | 默认值 |
|------|--------|
| MATCH | 3 |
| MISMATCH | -2 |
| GAP_OPEN | -3 |
| GAP_EXT | -1 |

## 算法

使用 Smith-Waterman 局部比对算法，支持仿射缺口罚分模型：

- **E 矩阵**：处理目标序列方向的水平缺口
- **F 矩阵**：处理查询序列方向的垂直缺口
- **H 矩阵**：记录最优局部比对得分
- **Traceback**：从最高得分位置回溯，重建比对路径

## License

[MIT](LICENSE)
