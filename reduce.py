#!/usr/bin/env python3
"""
reduce.py — 在服务器上把 haumea_clones.py 的原始输出精简成可以传回本地的小文件。

原始数据: 每 400 年 (out_steps x dt) 一行, 全部天体的 xv 和 elems, float64, 约 158 GB。
精简后 (每种组合一个文件, 默认放在与结果文件夹同一层的 <结果文件夹>_<间隔>yr_<精度>/,
如 result_20261130_10000yr_float32/):

  <组合>.npz
    t            (nt,)              每个窗口的起点时刻 [yr, 从 base 历元起]
    win_nrows    (nt,)              每个窗口包含的原始行数 (tmax 不能被间隔整除时, 最后一个窗口较短;
                                    能整除时最后一个窗口只有 t = tmax 这一行)
    sims         (S,)               任务编号
    clones       (C,)               克隆名 H0000 ...
    bodies       (B,)               保留的有质量天体 (默认 Neptune)
    clone_elems  (S, C, nt, 6)      克隆在窗口起点的日心根数 a, e, inc, Omega, omega, M
    body_elems   (S, B, nt, 6)      有质量天体在窗口起点的日心根数
    clone_xv / body_xv              (加 --xv 时) 窗口起点的质心系 x, y, z, vx, vy, vz
    win_qmin, win_emax, win_amin, win_amax   (S, C, nt)
                                    每个窗口内 (用完整的 400 年分辨率) 的 q 最小值、e 最大值、a 最小/最大值
    res_mean, res_R  (S, C, nt)     (有 Neptune 时) 12:7 共振角 phi = 12 lam_H - 7 lam_N - 5 varpi_H
                                    在窗口内的圆均值 [rad] 和平均合成向量长度 R
                                    (R ~ 1: 天平动, 角度集中; R ~ 0: 环流)
    克隆被移除之后、任务提前结束之后都是 NaN。数据类型默认 float32。
  <组合>_fates.csv     每个克隆一行: 结局、结局时刻、各里程碑的首次时刻
  <组合>_events.json   全部逃逸/碰撞事件 (含当时的完整状态)
  <组合>_config.json, <组合>_env.json   原计算的参数和环境
  reduce_log.txt       日志 (含共振角分辨率检查)

用法 (在服务器的项目文件夹中):
  venv-official/bin/python reduce.py --result result_20261130 --every-yr 10000
  venv-official/bin/python reduce.py --result result_20261130 --every-yr 2000 --bodies Neptune,Pluto --xv
  # 个别任务的完整分辨率 (400 yr), 输出到单独的文件夹:
  venv-official/bin/python reduce.py --result result_20261130 --every-yr 400 --configs fma_trace \
      --sims 3,17 --xv --out result_20261130_detail_fma_trace_3_17

然后在本地:
  rsync -avz --partial 服务器:haumea_study/result_20261130_10000yr_float32 ./
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import csv
import glob
import json
import math
import shutil
import sys
import time
import traceback
from multiprocessing import Pool

import numpy as np

TWOPI = 2.0 * math.pi
MILESTONES = ["q_lt_30", "q_lt_19.2", "q_lt_9.5", "q_lt_5.2", "q_lt_1", "da_gt_2", "e_ge_1", "r_gt_escape"]


# =============================================================================
# 日志
# =============================================================================
LOGFILE = None


def log(msg):
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    text = "".join(f"[{stamp}] {l}\n" for l in str(msg).rstrip("\n").split("\n"))
    sys.stdout.write(text)
    sys.stdout.flush()
    if LOGFILE:
        with open(LOGFILE, "a") as f:
            f.write(text)


def fmt_dur(s):
    s = int(round(s))
    if s < 60:
        return f"{s}s"
    h, m = divmod(s // 60, 60)
    return f"{h}h {m}min"


# =============================================================================
# 单个任务的精简 (在子进程中运行)
# =============================================================================
def window_reduce(x, stride, nt, func):
    """x: (n_rows, ...) -> (nt, ...); 每 stride 行一个窗口, 用 func (nanmin 等) 归约。全 NaN 的窗口给 NaN。"""
    n = x.shape[0]
    pad = nt * stride - n
    if pad > 0:
        x = np.concatenate([x, np.full((pad,) + x.shape[1:], np.nan)], axis=0)
    x = x[: nt * stride].reshape((nt, stride) + x.shape[1:])
    with np.errstate(all="ignore"), _quiet():
        return func(x, axis=1)


class _quiet:
    """屏蔽 'All-NaN slice' / 'Mean of empty slice' 警告 (被移除的克隆本来就全是 NaN)。"""
    def __enter__(self):
        import warnings
        self._w = warnings.catch_warnings()
        self._w.__enter__()
        warnings.simplefilter("ignore", RuntimeWarning)

    def __exit__(self, *a):
        self._w.__exit__(*a)


def reduce_sim(job):
    """返回一个 dict; 出错时返回 {'sim': s, 'error': traceback}。"""
    simdir, stride, nt, body_names, want_xv, dtype = job
    s = int(os.path.basename(simdir).split("_")[1])
    try:
        S = json.load(open(os.path.join(simdir, "summary.json")))
        slots = S["slots"]
        clones = [n for n in slots if n.startswith("H") and n[1:].isdigit()]
        ic = [slots.index(n) for n in clones]
        ib = [slots.index(n) for n in body_names]
        iN = slots.index("Neptune") if "Neptune" in slots else None

        # 逐块读取, 只保留需要的列 (避免一次读入 400 MB)
        t_l, cel_l, bel_l, cxv_l, bxv_l, nep_l = [], [], [], [], [], []
        for f in sorted(glob.glob(os.path.join(simdir, "chunks", "chunk_*.npz"))):
            with np.load(f) as d:
                el = d["elems"]
                t_l.append(d["t"])
                cel_l.append(el[:, ic, :].astype(np.float64))
                bel_l.append(el[:, ib, :].astype(np.float64))
                if iN is not None:
                    nep_l.append(el[:, iN, :].astype(np.float64))
                if want_xv:
                    xv = d["xv"]
                    cxv_l.append(xv[:, ic, :])
                    bxv_l.append(xv[:, ib, :])
        t = np.concatenate(t_l)
        cel = np.concatenate(cel_l)          # (n, C, 6)
        bel = np.concatenate(bel_l)          # (n, B, 6)
        n = len(t)

        def sample(x):
            """取每个窗口起点的那一行, 不足 nt 的部分补 NaN。"""
            out = np.full((nt,) + x.shape[1:], np.nan, dtype=dtype)
            k = min(nt, (n - 1) // stride + 1)
            out[:k] = x[0: k * stride: stride][:k]
            return out

        a, e = cel[:, :, 0], cel[:, :, 1]
        q = a * (1.0 - e)
        r = {
            "sim": s, "clones": clones, "t_rows": n,
            "clone_elems": np.moveaxis(sample(cel), 0, 1),          # (C, nt, 6)
            "body_elems": np.moveaxis(sample(bel), 0, 1),           # (B, nt, 6)
            "win_qmin": window_reduce(q, stride, nt, np.nanmin).T.astype(dtype),
            "win_emax": window_reduce(e, stride, nt, np.nanmax).T.astype(dtype),
            "win_amin": window_reduce(a, stride, nt, np.nanmin).T.astype(dtype),
            "win_amax": window_reduce(a, stride, nt, np.nanmax).T.astype(dtype),
            "t_first": float(t[0]), "dt_row": float(t[1] - t[0]) if n > 1 else float("nan"),
        }
        if want_xv:
            r["clone_xv"] = np.moveaxis(sample(np.concatenate(cxv_l)), 0, 1)
            r["body_xv"] = np.moveaxis(sample(np.concatenate(bxv_l)), 0, 1)

        if iN is not None:
            nep = np.concatenate(nep_l)                              # (n, 6)
            lamN = nep[:, 3] + nep[:, 4] + nep[:, 5]
            varpiH = cel[:, :, 3] + cel[:, :, 4]
            lamH = varpiH + cel[:, :, 5]
            phi = 12.0 * lamH - 7.0 * lamN[:, None] - 5.0 * varpiH  # (n, C)
            phi[e >= 1.0] = np.nan                                   # 双曲轨道没有意义
            c, sn = np.cos(phi), np.sin(phi)
            cm = window_reduce(c, stride, nt, np.nanmean)
            sm = window_reduce(sn, stride, nt, np.nanmean)
            r["res_mean"] = (np.arctan2(sm, cm) % TWOPI).T.astype(dtype)
            r["res_R"] = np.hypot(cm, sm).T.astype(dtype)
            # 分辨率检查: 相邻两行 (400 年) 之间 phi 的变化量
            dphi = np.abs(np.angle(np.exp(1j * np.diff(phi, axis=0))))
            dphi = dphi[np.isfinite(dphi)]
            r["dphi_hist"] = np.histogram(dphi, bins=[0, 0.1, 0.3, 1.0, math.pi / 2, math.pi + 1e-9])[0]
        return r
    except Exception:
        return {"sim": s, "error": traceback.format_exc()}


# =============================================================================
# 每种组合
# =============================================================================
def reduce_config(cdir, outdir, a):
    tag = os.path.basename(cdir)
    cfg = json.load(open(os.path.join(cdir, "config.json")))
    row_yr = cfg["out_steps"] * cfg["dt"]
    stride = a.stride                                      # 由 main() 统一确定
    n_full = int(round(cfg["tmax"] / row_yr)) + 1           # 跑满时的行数 (含 t=0 和 t=tmax)
    nt = (n_full - 1) // stride + 1                         # 窗口数; 窗口 k 覆盖原始第 k*stride 行起的 stride 行
    win_nrows = np.array([min(stride, n_full - k * stride) for k in range(nt)])

    alldirs = glob.glob(os.path.join(cdir, "sim_*"))
    if a.sims is not None:
        alldirs = [d for d in alldirs if int(os.path.basename(d).split("_")[1]) in a.sims]
    simdirs = sorted(d for d in alldirs if os.path.exists(os.path.join(d, "summary.json")))
    missing = sorted(set(alldirs) - set(simdirs))
    if missing:
        log(f"[{tag}] 警告: {len(missing)} 个任务没有 summary.json (未完成或出错), 跳过: "
            f"{[os.path.basename(m) for m in missing][:10]}")
    bodies = [b for b in a.bodies.split(",") if b]
    if (n_full - 1) % stride:
        log(f"[{tag}] 注意: tmax = {cfg['tmax']:g} yr 不能被 {a.every_yr:g} yr 整除, "
            f"最后一个窗口只有 {win_nrows[-1]} 行 ({win_nrows[-1]*row_yr:g} yr), 见 win_nrows")
    log(f"[{tag}] {len(simdirs)} 个任务; 原始间隔 {row_yr:g} yr -> 每 {a.every_yr:g} yr "
        f"(每 {stride} 行取 1 行), 每个任务 {nt} 行; 保留天体: {bodies}")

    t0 = time.time()
    dtype = np.float32 if a.dtype == "float32" else np.float64
    jobs = [(d, stride, nt, bodies, a.xv, dtype) for d in simdirs]
    results = []
    with Pool(processes=a.workers, maxtasksperchild=4) as pool:
        for i, r in enumerate(pool.imap_unordered(reduce_sim, jobs), 1):
            if "error" in r:
                log(f"[{tag}] sim {r['sim']:04d} ERROR\n{r['error']}")
            else:
                results.append(r)
            if i % 16 == 0 or i == len(jobs):
                log(f"[{tag}] 已处理 {i}/{len(jobs)} (elapsed {fmt_dur(time.time() - t0)})")
    if not results:
        log(f"[{tag}] 没有可用的结果")
        return
    results.sort(key=lambda r: r["sim"])

    clones = results[0]["clones"]
    if any(r["clones"] != clones for r in results):
        raise SystemExit(f"[{tag}] 各任务的克隆名单不一致")
    tt = (results[0]["t_first"] + np.arange(nt) * a.every_yr).astype(np.float64)
    out = {"t": tt, "sims": np.array([r["sim"] for r in results]),
           "clones": np.array(clones), "bodies": np.array(bodies),
           "every_yr": a.every_yr, "row_yr": row_yr, "win_nrows": win_nrows,
           "elem_columns": np.array(
               ["a", "e", "inc", "Omega", "omega", "M"]),
           "xv_columns": np.array(["x", "y", "z", "vx", "vy", "vz"])}
    keys = ["clone_elems", "body_elems", "win_qmin", "win_emax", "win_amin", "win_amax"]
    if "res_mean" in results[0]:
        keys += ["res_mean", "res_R"]
    if a.xv:
        keys += ["clone_xv", "body_xv"]
    for k in keys:
        out[k] = np.stack([r[k] for r in results])
    fn = os.path.join(outdir, f"{tag}.npz")
    np.savez_compressed(fn + ".tmp.npz", **out)
    os.replace(fn + ".tmp.npz", fn)
    log(f"[{tag}] 写入 {fn}  ({os.path.getsize(fn)/1e6:.1f} MB)")

    # 共振角分辨率检查
    if "dphi_hist" in results[0]:
        h = np.sum([r["dphi_hist"] for r in results], axis=0)
        frac = h / max(h.sum(), 1)
        labels = ["<0.1", "0.1-0.3", "0.3-1", "1-pi/2", ">pi/2"]
        log(f"[{tag}] 共振角相邻两行 ({row_yr:g} yr) 的变化量 |dphi| [rad] 分布: " +
            ", ".join(f"{l}: {100*f:.2f}%" for l, f in zip(labels, frac)))
        if frac[3] + frac[4] > 0.01:
            log(f"[{tag}] 注意: 超过 1% 的相邻两行 |dphi| > 1 rad, {row_yr:g} yr 的分辨率对共振角可能不够 (可能混叠)")

    # 结局表和事件
    with open(os.path.join(outdir, f"{tag}_fates.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sim", "clone", "status_sim", "fate", "t_fate", "t_final_sim", "max_rel_dE"] +
                   [f"t_{m}" for m in MILESTONES])
        events = []
        for d in simdirs:
            S = json.load(open(os.path.join(d, "summary.json")))
            for n, v in S["clones"].items():
                w.writerow([S["sim_id"], n, S["status"], v["fate"], v["t_fate"], S["t_final"],
                            S["max_rel_dE"]] + [v["milestones"].get(m) for m in MILESTONES])
            for ev in S["events"]:
                events.append(dict(ev, sim=S["sim_id"]))
    with open(os.path.join(outdir, f"{tag}_events.json"), "w") as f:
        json.dump(events, f, indent=1, default=float)
    for name in ("config.json", "env.json"):
        src = os.path.join(cdir, name)
        if os.path.exists(src):
            shutil.copy(src, os.path.join(outdir, f"{tag}_{name}"))
    log(f"[{tag}] 写入 {tag}_fates.csv ({len(simdirs) * len(clones)} 个克隆), "
        f"{tag}_events.json ({len(events)} 个事件); 用时 {fmt_dur(time.time() - t0)}")


def main():
    global LOGFILE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result", required=True, help="结果文件夹, 如 result_20261130")
    ap.add_argument("--every-yr", type=float, default=10000.0,
                    help="精简后每多少年一行。不是原始间隔 (400 yr) 的整数倍时, 自动取最接近的整数倍")
    ap.add_argument("--bodies", default="Neptune", help="要保留的有质量天体, 逗号分隔")
    ap.add_argument("--configs", default=None, help="只处理这些组合 (逗号分隔); 默认全部")
    ap.add_argument("--sims", default=None,
                    help="只处理这些任务, 如 3,17,40-45 (默认全部)。用于以完整分辨率提取个别任务")
    ap.add_argument("--xv", action="store_true", help="同时保存窗口起点的 xv")
    ap.add_argument("--dtype", choices=["float32", "float64"], default="float32")
    ap.add_argument("--workers", type=int, default=44)
    ap.add_argument("--out", default=None,
                    help="输出文件夹; 默认与结果文件夹同一层的 <result>_<间隔>yr_<精度>, 如 result_20261130_10000yr_float32")
    a = ap.parse_args()
    if a.sims:
        sel = set()
        for part in a.sims.split(","):
            lo, _, hi = part.partition("-")
            sel.update(range(int(lo), int(hi or lo) + 1))
        a.sims = sel

    a.result = a.result.rstrip("/")
    cdirs = sorted(os.path.dirname(f) for f in glob.glob(os.path.join(a.result, "*", "config.json")))
    if a.configs:
        want = a.configs.split(",")
        cdirs = [c for c in cdirs if os.path.basename(c) in want]
    if not cdirs:
        raise SystemExit(f"{a.result} 中没有找到组合 (含 config.json 的子文件夹)")

    # 原始输出间隔 (各组合必须相同), 并把 --every-yr 调整为它的整数倍
    rows = {round(json.load(open(os.path.join(c, "config.json")))["out_steps"] *
                  json.load(open(os.path.join(c, "config.json")))["dt"], 9) for c in cdirs}
    if len(rows) != 1:
        raise SystemExit(f"各组合的原始输出间隔不同: {rows}; 请用 --configs 分开处理")
    row_yr = rows.pop()
    requested = a.every_yr
    a.stride = max(1, int(math.floor(requested / row_yr + 0.5)))   # 四舍五入
    a.every_yr = a.stride * row_yr
    adjusted = abs(a.every_yr - requested) > 1e-9 * max(1.0, requested)

    every_name = f"{int(round(a.every_yr))}" if abs(a.every_yr - round(a.every_yr)) < 1e-9 else f"{a.every_yr:g}"
    outdir = a.out or f"{a.result}_{every_name}yr_{a.dtype}"
    os.makedirs(outdir, exist_ok=True)
    LOGFILE = os.path.join(outdir, "reduce_log.txt")
    log(f"reduce.py 启动: result = {a.result}, every = {a.every_yr:g} yr, bodies = {a.bodies}, "
        f"xv = {a.xv}, dtype = {a.dtype}, workers = {a.workers}, 输出 = {outdir}")
    if adjusted:
        log(f"注意: --every-yr {requested:g} 不是原始输出间隔 {row_yr:g} yr 的整数倍, "
            f"改用最接近的 {a.every_yr:g} yr (每 {a.stride} 行取 1 行)")
    t0 = time.time()
    for c in cdirs:
        reduce_config(c, outdir, a)
    total = sum(os.path.getsize(f) for f in glob.glob(os.path.join(outdir, "*")))
    log(f"全部完成: {len(cdirs)} 个组合, 输出 {outdir} 共 {total/1e6:.1f} MB, 用时 {fmt_dur(time.time() - t0)}")


if __name__ == "__main__":
    main()
