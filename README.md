# Haumea 轨道稳定性验证

检验原计算 (giants_dwarfs, FMA wheel + TRACE) 中 Haumea 约 21% 失稳、2 次被抛出,
是否受 FMA 编译或积分器的影响。

| 组合 | 环境 | 积分器 | 比较对象 |
|---|---|---|---|
| `fma_trace` | FMA wheel (`venv-fma`) | TRACE | 中心构型 |
| `off_trace` | 官方 wheel 5.2.2 | TRACE | 与 `fma_trace` 比较 → FMA 的影响 |
| `fma_mercurius` | FMA wheel | MERCURIUS | 与 `fma_trace` 比较 → 积分器的影响 |

每种组合 128 个模拟 × 8 个无质量 Haumea 克隆 = 1024 个克隆, dt = 0.2 yr, 1 亿年。
设置和判据的细节见 `haumea_clones.py` 开头的说明。

## 文件

| 文件 | 内容 |
|---|---|
| `haumea_clones.py` | 计算程序 (`build-base` 生成初始条件, `run` 用进程池计算) |
| `run_three.sh` | 依次运行三种组合 |
| `base_solar_system.bin` | 原计算的初始条件 (2024-01-01, JPL Horizons; 14 个天体: Sun, 8 颗行星, Ceres, Pluto, Eris, Haumea, Makemake)。`build-base` 从中挑出 Sun + 木土天海 + Ceres, Pluto, Eris, Makemake + Haumea |

## 在服务器上运行

```bash
git clone <仓库地址> haumea_study
cd haumea_study

# 两个环境都用原计算 .venv 的 Python (3.13.18) 来建, 保证版本一致 (wheel 是 cp313)
PY=/export/home/c2128/Centaurs/.venv/bin/python

# 1. FMA wheel 的环境
$PY -m venv venv-fma
venv-fma/bin/pip install numpy
venv-fma/bin/pip install --no-deps /export/home/c2128/Centaurs/wheels/rebound-5.2.2-*.whl
#    确认与原计算用的是同一个二进制 (两行哈希应相同):
sha256sum venv-fma/lib/python3*/site-packages/librebound*.so \
          /export/home/c2128/Centaurs/.venv/lib/python3*/site-packages/librebound*.so

# 2. 官方 wheel 的环境 (rebound 版本必须与 FMA wheel 相同)
$PY -m venv venv-official
venv-official/bin/pip install numpy "rebound==5.2.2" --only-binary=:all:

# 3. 短测试 (几分钟, 结果放在 result_test/, 不影响正式计算)
RESULT=result_test NSIMS=2 CLONES=4 WORKERS=2 TMAX=1e5 bash run_three.sh
rm -rf result_test

# 4. 正式计算 (在 tmux 中)
tmux new -s haumea
bash run_three.sh
```

中断后重新执行 `bash run_three.sh` 即可 (即使已经过了一天): 会继续使用同一个结果文件夹,
已完成的模拟跳过, 未完成的从 checkpoint 续算 (逐位相同)。
如果续算前 `haumea_clones.py` 被改动过, 脚本会拒绝运行。

## 输出

所有输出放在 `result_YYYYMMDD/` (第一次启动的日期) 下, 整个文件夹复制到本机即可:

```
result_YYYYMMDD/
  base_giants_dwarfs.bin/.json     由 base_solar_system.bin 生成的初始条件
  code/                            运行时的代码副本和 git 版本号
  log_<组合>.txt                   每个任务的开始、结束 (时长, 积分完成度, 进度, 累计时间)、报错 (完整堆栈)
  log_all.txt                      终端上显示的全部内容 (含警告和报错)
  fma_trace/  off_trace/  fma_mercurius/
    config.json  env.json          参数; REBOUND 版本和 FMA 指令数
    sim_XXXX/
      summary.json                 状态、每个克隆的命运 (alive / escape / collision:<天体>) 和里程碑时刻、全部事件
      chunks/chunk_*.npz           每 2000 步一行: t [yr, 从 base 历元起], xv (质心系), elems (日心 a, e, inc, Omega, omega, M)
      archive.bin                  每 1 万年一个 Simulationarchive 快照, 可逐位重放任意一段
      state.json                   续算用
```

`xv` 和 `elems` 的第二维 = 9 个有质量天体 + 8 个克隆 (H0000–H0007), 顺序见 `summary.json` 的 `slots`;
被移除的克隆之后为 NaN。

复制到本机:

```bash
rsync -av 服务器:haumea_study/result_YYYYMMDD ./
```