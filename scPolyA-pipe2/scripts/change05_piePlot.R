# Aim: pie plot

dat=data.frame(
    motif=c("AATA", "AATB", "AATC", "AATD", "AATE"),
    Freq=c(0.4,0.3,0.2,0.06,0.04)
)

dat$value=dat$Freq
dat$group=dat$motif

# 1 not
ggplot(dat, aes(x = 1, y = value, fill = group)) +
  geom_col(width = 1, color = NA) +
  coord_polar(theta = "y") +
  theme_void() +
  # 单独绘制整个圆形的黑色边框
  annotate(
    "path",
    x = cos(seq(0, 2*pi, length.out = 300)),
    y = sin(seq(0, 2*pi, length.out = 300)),
    color = "black",
    linewidth = 0.5
  )

# 2 not
ggplot(dat, aes(x = 1, y = value, fill = group)) +
  geom_col(width = 1, color = NA) +
  coord_polar(theta = "y") +
  geom_point(
    data = data.frame(x = 1, y = 0),
    aes(x = x, y = y),
    inherit.aes = FALSE,
    shape = 21,
    size = 0,
    stroke = 5,
    color = "black"
  ) +
  theme_void()


# 
library(ggplot2)

# 1. 创建示例数据
df <- data.frame(
  category = c("A", "B", "C", "D"),
  value = c(30, 25, 20, 25)
)

dat$category=dat$motif

# 2. 绘图
# 可以的效果：
 ggplot(dat, aes(x = "", y = value, fill = category)) +
  # 使用 geom_col 或 geom_bar(stat="identity") 绘制堆叠柱状图
  # width=1 确保柱子占满宽度，避免转换后中心出现空洞
  geom_col(width = 1, color = NA) +

   # 关键：用 hline 画外圆，yintercept = 总高度（=1）
  geom_vline(xintercept = 1.5, color = "black", linewidth = 1) +
  
  # 转换为极坐标系
  coord_polar(theta = "y", start = 0, direction = -1) +
  
  # 3. 主题设置：去除所有白边、网格、坐标轴和背景
  theme_void() +  # 基础清空主题
  
  # 进一步微调，确保没有任何残留边框或背景色
  theme(
    plot.background = element_rect(fill = "transparent", color = NA), # 画布背景透明
    panel.background = element_rect(fill = "transparent", color = NA), # 面板背景透明
    legend.background = element_rect(fill = "transparent", color = NA), # 图例背景透明
    legend.key = element_rect(fill = "transparent", color = NA),       # 图例键背景透明
  )+
  scale_fill_brewer(palette = "Set2")


