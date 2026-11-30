#!/bin/bash
# =============================================================================
# 依次运行三种组合 (每种 128 个模拟 x 8 个克隆 = 1024 个克隆, 44 个进程):
#   1. fma_trace      : FMA wheel   + TRACE      (中心构型, 与原计算最接近)
#   2. off_trace      : 官方 wheel  + TRACE      (与 1 比较 -> FMA 的影响)
#   3. fma_mercurius  : FMA wheel   + MERCURIUS  (与 1 比较 -> 积分器的影响)
#
# 所有输出放在 result_YYYYMMDD/ (第一次启动的日期) 下:
#   result_YYYYMMDD/
#     base_giants_dwarfs.bin/.json   由 base_solar_system.bin 生成的初始条件
#     fma_trace/  off_trace/  fma_mercurius/   计算结果 (见 README)
#     log_<组合>.txt                 每个任务的开始、结束 (时长, 积分完成度, 进度, 累计时间)、报错
#     log_all.txt                    终端上显示的全部内容 (含警告和报错)
#     code/                          运行时的 haumea_clones.py、run_three.sh 和 git 版本号
#
# 用法 (建议在 tmux 中运行):
#   bash run_three.sh
# 中断后 (即使已经过了一天) 重新执行同一命令即可: 会继续使用 .current_result 中记录的
# 同一个结果文件夹, 已完成的模拟跳过, 未完成的从 checkpoint 续算。
# 三种组合全部完成后 .current_result 会被删除, 下次执行就是新日期的新实验。
#
# 短测试 (不改脚本, 用环境变量覆盖规模, 结果放在单独的文件夹):
#   RESULT=result_test NSIMS=2 CLONES=4 TMAX=1e5 bash run_three.sh
# =============================================================================
set -u
cd "$(dirname "$0")"

# ---- 路径 (按需修改) --------------------------------------------------------
FMA=${FMA:-$PWD/venv-fma/bin/python}                        # FMA wheel 的环境 (由 /export/home/c2128/Centaurs/wheels 中的 wheel 安装)
OFF=${OFF:-$PWD/venv-official/bin/python}                    # 官方 wheel 5.2.2 的环境
SRC=${SRC:-$PWD/base_solar_system.bin}                        # 初始条件 (天体名字已存在文件里)
H=$PWD/haumea_clones.py

# ---- 计算规模 (可用环境变量覆盖) --------------------------------------------
NSIMS=${NSIMS:-128}       # 模拟数
CLONES=${CLONES:-8}       # 每个模拟的克隆数
WORKERS=${WORKERS:-44}    # 同时运行的进程数
TMAX=${TMAX:-1e8}         # 积分时长 (yr)
DT=${DT:-0.2}             # 步长 (yr)

# ---- 结果文件夹 -------------------------------------------------------------
# 用环境变量 RESULT 指定文件夹时 (如短测试), 不读也不写 .current_result,
# 以免短测试的文件夹被正式计算误用
if [ -n "${RESULT:-}" ]; then
    USE_MARKER=0
else
    USE_MARKER=1
    if [ -f .current_result ]; then
        RESULT=$(cat .current_result)                 # 续算: 沿用上次的文件夹
    else
        RESULT=result_$(date +%Y%m%d)
    fi
    echo "$RESULT" > .current_result
fi
mkdir -p "$RESULT/code"

# 从这里开始, 终端上显示的所有内容 (包括 Python 的警告和报错) 同时追加到 log_all.txt
exec > >(tee -a "$RESULT/log_all.txt") 2>&1
echo "[$(date '+%F %T')] run_three.sh 启动, 结果文件夹: $RESULT"

# 保存运行时的代码和 git 版本 (只在第一次保存, 续算时不覆盖)
if [ ! -f "$RESULT/code/haumea_clones.py" ]; then
    cp haumea_clones.py run_three.sh "$RESULT/code/"
    { git rev-parse HEAD 2>/dev/null || echo "not a git repo"; git status --short 2>/dev/null; } \
        > "$RESULT/code/git_version.txt"
fi
if ! cmp -s haumea_clones.py "$RESULT/code/haumea_clones.py"; then
    echo "错误: haumea_clones.py 与 $RESULT 开始时的版本不同! 续算结果可能与不中断时不一致。"
    echo "      如确实要继续, 请先把代码恢复到 $RESULT/code/ 中的版本。"
    exit 1
fi

# ---- 0. 初始条件 (每个结果文件夹只生成一次) ---------------------------------
BASE=$RESULT/base_giants_dwarfs.bin
if [ ! -f "$BASE" ]; then
    set -o pipefail
    # 文件里的天体带有名字, 从中挑出 Sun + 木土天海 + Ceres, Pluto, Eris, Makemake + Haumea
    $FMA "$H" build-base --source "$SRC" --bodies giants_dwarfs \
        --out-dir "$RESULT" 2>&1 | tee "$RESULT/log_build_base.txt" \
        || { echo "build-base 失败, 见 $RESULT/log_build_base.txt"; exit 1; }
    set +o pipefail
fi

# ---- 1-3. 依次运行 ----------------------------------------------------------
COMMON="--base $BASE --out $RESULT --n-sims $NSIMS --clones $CLONES --workers $WORKERS --dt $DT --tmax $TMAX"
FAILED=0
run () {   # run <组合名> <python> <expect-fma> [额外参数...]
    local tag=$1 py=$2 fma=$3; shift 3
    echo "[$(date '+%F %T')] start $tag"
    # Python 自己把每一行写入 $RESULT/log_<组合>.txt, 同时打印到终端 (-> log_all.txt)
    $py "$H" run $COMMON --tag "$tag" --expect-fma "$fma" "$@"
    local rc=$?
    echo "[$(date '+%F %T')] end   $tag (exit $rc)"
    [ $rc -eq 0 ] || FAILED=1
}

run fma_trace     "$FMA" yes
run off_trace     "$OFF" no
run fma_mercurius "$FMA" yes --integrator mercurius

# ---- 全部完成后检查: 每个组合都应有 NSIMS 个 summary.json -------------------
ALLDONE=1
for tag in fma_trace off_trace fma_mercurius; do
    n=$(ls "$RESULT/$tag"/sim_*/summary.json 2>/dev/null | wc -l)
    echo "$tag: 完成 $n / $NSIMS 个模拟"
    [ "$n" -eq "$NSIMS" ] || ALLDONE=0
done
if [ $FAILED -eq 0 ] && [ $ALLDONE -eq 1 ]; then
    [ $USE_MARKER -eq 1 ] && rm -f .current_result
    echo "全部完成。结果在 $RESULT/"
else
    echo "尚未全部完成 (出错或被中断)。重新执行 bash run_three.sh 会在 $RESULT/ 中续算。"
fi