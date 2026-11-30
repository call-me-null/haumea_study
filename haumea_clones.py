#!/usr/bin/env python3
"""
haumea_clones.py — Haumea 轨道稳定性验证 (REBOUND 5.x, 推荐 5.2.2 / 5.2.3)

只需要这一份代码。各种对照用参数切换:
  FMA / 官方 wheel   : 用哪个虚拟环境的 python 运行 (venv-fma/bin/python 或 venv-official/bin/python)
  积分器             : --integrator trace | mercurius | ias15 | whfast
  天体组合           : --bodies giants | giants_pluto | giants_dwarfs
  Haumea 的处理      : --haumea clones (无质量克隆, 默认) | massive (有质量, 每个模拟 1 个)

两个子命令
----------
1) build-base : 从你已有的初始条件文件 (如 base_horizons_all.bin) 中挑出所需天体,
                设置名字和半径, 移到质心系, 保存为 base_<组合>.bin。
                **只运行一次**, 之后所有构型、FMA/官方 都读同一个文件 (保证比特级相同的起点)。

   python haumea_clones.py build-base --source results_20261121/base_horizons_all.bin \
       --labels Sun,Mercury,Venus,Earth,Mars,Jupiter,Saturn,Uranus,Neptune,Ceres,Pluto,Eris,Haumea,Makemake \
       --bodies giants_dwarfs --out-dir bases

2) run : 用进程池同时跑多个模拟 (每个模拟 = 一个进程)。

   venv-fma/bin/python haumea_clones.py run --base bases/base_giants_dwarfs.bin \
       --tag fma_trace_gd --expect-fma yes --n-sims 44 --clones 12 --workers 44

模型与判据
----------
  * 单位 AU, yr, Msun。积分到 t0 + tmax (默认 1e8 yr), 步长 dt (默认 0.2 yr)。
  * 克隆: Haumea 的状态 + 相对 1e-12 的随机位置扰动, 质量 0, 半径 0, 名字 H0000, H0001, ...
          (模拟 0 的克隆 0 不加扰动)。
  * 行星扰动: TRACE 中只有测试粒子参与的交会不改变行星的轨迹, 所以如果各模拟的行星
          初始状态完全相同, 所有模拟的行星轨迹会逐位相同。为了采样行星自身的混沌,
          模拟 s>0 的所有有质量天体 (太阳除外) 加相对 1e-12 的位置扰动 (--planet-perturb)。
  * 逃逸: 离质心 r > 10000 AU 且 质心能量 > 0 -> 记录, 克隆移除 / 有质量 Haumea 结束模拟。
          只超过 10000 AU 但能量 < 0 的, 只记里程碑 r_gt_escape, 继续积分。
  * 碰撞: collision = "direct"; 太阳和行星用实际半径, 克隆半径 0。
          克隆撞上天体 -> 记录并移除克隆; 两个有质量天体相撞 -> 记录并结束模拟。
          另外: TRACE 不对测试粒子做近日点切换, 克隆穿过太阳的瞬间几乎不可能恰好落在
          步末, 所以对克隆额外采用 "日心 q < 太阳半径" 判定为撞太阳 (每次输出时检查)。
  * 里程碑 (首次时刻): q<30, q<19.2, q<9.5, q<5.2, q<1, |a-a0|>2 AU, e>=1, r>10000 AU。
  * 输出: 每 --out-steps (默认 2000) 步记录一次所有天体的 xv (质心系) 和日心根数
          (a, e, inc, Omega, omega, M)。按 checkpoint 分块写入 chunks/, 不占内存。
  * checkpoint: 每 --ckpt-every 次输出 (默认 25 次 = 1e4 yr) 向 archive.bin 追加一个
          Simulationarchive 快照并写 state.json。中断后重新执行同一命令即可续算
          (逐位相同)。archive.bin 同时用于事后重放任意一段的细节。

输出目录:  <out>/<tag>/
    env.json                   REBOUND 版本、FMA 指令数、python 路径
    config.json                本构型的全部参数
    sim_0007/archive.bin       Simulationarchive (每 ckpt 一个快照)
    sim_0007/chunks/chunk_00012.npz   t, xv, elems  (按 ckpt 分块)
    sim_0007/state.json        续算用
    sim_0007/summary.json      结束后的摘要: 状态、各克隆的命运和里程碑、全部事件
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import glob
import hashlib
import json
import math
import platform
import re
import shutil
import struct
import subprocess
import sys
import time
import traceback
from multiprocessing import Pool

import numpy as np
import rebound

# =============================================================================
# 常数
# =============================================================================
AU_KM = 149597870.7
RADIUS_KM = {  # 平均半径
    "Sun": 695700.0, "Mercury": 2439.7, "Venus": 6051.8, "Earth": 6371.0, "Mars": 3389.5,
    "Jupiter": 69911.0, "Saturn": 58232.0, "Uranus": 25362.0, "Neptune": 24622.0,
    "Ceres": 469.7, "Pluto": 1188.3, "Eris": 1163.0, "Makemake": 715.0, "Haumea": 780.0,
}
GIANTS = ["Jupiter", "Saturn", "Uranus", "Neptune"]
BODY_SETS = {
    "giants":        GIANTS,
    "giants_pluto":  GIANTS + ["Pluto"],
    "giants_dwarfs": GIANTS + ["Ceres", "Pluto", "Eris", "Makemake"],
}
ELEM_COLUMNS = ["a", "e", "inc", "Omega", "omega", "M"]
XV_COLUMNS = ["x", "y", "z", "vx", "vy", "vz"]


def milestone_tests(escape_r):
    # (键, 判定函数(a, e, q, r_bary, a0))   -- 记录首次满足的时刻
    return [
        ("q_lt_30",   lambda a, e, q, r, a0: q < 30.0),
        ("q_lt_19.2", lambda a, e, q, r, a0: q < 19.2),
        ("q_lt_9.5",  lambda a, e, q, r, a0: q < 9.5),
        ("q_lt_5.2",  lambda a, e, q, r, a0: q < 5.2),
        ("q_lt_1",    lambda a, e, q, r, a0: q < 1.0),
        ("da_gt_2",   lambda a, e, q, r, a0: e < 1.0 and abs(a - a0) > 2.0),
        ("e_ge_1",    lambda a, e, q, r, a0: e >= 1.0),
        ("r_gt_escape", lambda a, e, q, r, a0: r > escape_r),
    ]


# =============================================================================
# 小工具
# =============================================================================
def state_hash(sim):
    buf = bytearray()
    for p in sim.particles:
        buf += struct.pack("<7d", p.m, p.x, p.y, p.z, p.vx, p.vy, p.vz)
    return hashlib.sha256(bytes(buf)).hexdigest()


def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return x, z ^ (z >> 31)


def random_unit(seed_a, seed_b):
    """纯整数随机数 -> 单位向量。与平台、numpy、FMA 无关, 各环境结果逐位相同。"""
    st = ((seed_a * 0x2545F4914F6CDD1D) ^ (seed_b * 0x9E3779B97F4A7C15) ^ 0xD1B54A32D192ED03) \
        & 0xFFFFFFFFFFFFFFFF
    u = []
    for _ in range(3):
        st, z = splitmix64(st)
        u.append((z >> 11) * (1.0 / 9007199254740992.0) * 2.0 - 1.0)
    n = math.sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2])
    return u[0] / n, u[1] / n, u[2] / n


def perturb_position(p, rel, seed_a, seed_b):
    """位置加相对大小 rel 的随机扰动 (只用 Python 的 IEEE double 运算)。"""
    if rel == 0.0:
        return
    r = math.sqrt(p.x * p.x + p.y * p.y + p.z * p.z)
    ux, uy, uz = random_unit(seed_a, seed_b)
    s = rel * r
    p.x = p.x + s * ux
    p.y = p.y + s * uy
    p.z = p.z + s * uz


def fma_count():
    """用 objdump 统计 librebound 中的 FMA 指令数 (排除 WHFast512 手写汇编)。"""
    try:
        d = os.path.dirname(rebound.__file__)
        lib = (glob.glob(os.path.join(d, "..", "librebound*.so")) +
               glob.glob(os.path.join(d, "librebound*.so")) +
               glob.glob(os.path.join(d, "..", "librebound*.dylib")))[0]
        out = subprocess.run(["objdump", "-d", "--no-show-raw-insn", lib],
                             capture_output=True, text=True, check=True).stdout
    except Exception as e:
        return None, repr(e)
    rx = re.compile(r"\bv?fn?m(add|sub)(132|213|231)?[ps][sd]\b") \
        if platform.machine() in ("x86_64", "AMD64") else re.compile(r"\bfn?m(add|sub)\b")
    n, func = 0, ""
    for line in out.splitlines():
        m = re.match(r"^[0-9a-f]+ <(.+)>:$", line)
        if m:
            func = m.group(1)
            continue
        if "\t" in line and not ("512" in func or func.startswith(".")):
            if rx.match(line.split("\t", 1)[1].strip()):
                n += 1
    return n, os.path.realpath(lib)


def atomic_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=float)
    os.replace(tmp, path)


def now_str():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def fmt_dur(s):
    """秒 -> '13h 5min' (不到 1 分钟时 '42s')。"""
    s = int(round(s))
    if s < 60:
        return f"{s}s"
    h, m = divmod(s // 60, 60)
    return f"{h}h {m}min"


def log_line(logfile, tag, msg):
    """打印到终端并追加写入日志文件。多行消息 (如 traceback) 每行都加时间和组合名。
    每次调用只做一次 append 写入, 多个进程同时写同一文件也不会把行打乱。"""
    lines = str(msg).rstrip("\n").split("\n")
    text = "".join(f"[{now_str()}] [{tag}] {l}\n" for l in lines)
    sys.stdout.write(text)
    sys.stdout.flush()
    if logfile:
        with open(logfile, "a") as f:
            f.write(text)


def year_factor(sim):
    if abs(sim.G / (4 * math.pi ** 2) - 1.0) < 1e-3:
        return 1.0                      # 时间单位 = yr
    if abs(sim.G - 1.0) < 1e-12:
        return 2 * math.pi              # 时间单位 = yr/2π
    raise ValueError(f"无法识别的 G = {sim.G}")


# =============================================================================
# build-base
# =============================================================================
def cmd_build_base(a):
    try:
        src = rebound.Simulationarchive(a.source)[0]
    except Exception:
        src = rebound.Simulation(a.source)
    if a.labels:
        labels = a.labels.split(",")
    else:
        labels = [src.particles[i].name for i in range(src.N)]
    if len(labels) != src.N or any(not l for l in labels):
        raise SystemExit(f"源文件有 {src.N} 个粒子, 但名字列表是 {labels}; 请用 --labels 给出")
    wanted = ["Sun"] + BODY_SETS[a.bodies] + ["Haumea"]
    for w in wanted:
        if w not in labels:
            raise SystemExit(f"源文件中没有 {w}")

    sim = rebound.Simulation()
    try:
        u = src.units
        if all(u.get(k) for k in ("time", "length", "mass")):
            sim.units = (u["time"], u["length"], u["mass"])
    except Exception:
        pass
    sim.G = src.G          # 无论单位如何, G 与源文件逐位相同
    sim.t = src.t
    for w in wanted:
        p = src.particles[labels.index(w)].copy()
        sim.add(p)
        sim.particles[-1].name = w
        sim.particles[-1].r = RADIUS_KM[w] / AU_KM
    sim.move_to_com()
    os.makedirs(a.out_dir, exist_ok=True)
    fn = os.path.join(a.out_dir, f"base_{a.bodies}.bin")
    if os.path.exists(fn) and not a.force:
        raise SystemExit(f"{fn} 已存在 (所有计算都依赖它, 不要覆盖; 确需覆盖请加 --force)")
    sim.save_to_file(fn, delete_file=True)
    chk = rebound.Simulation(fn)
    meta = {"bodies": a.bodies, "names": wanted, "source": os.path.abspath(a.source),
            "t0": sim.t, "G": sim.G, "rebound": rebound.__version__, "sha256": state_hash(chk)}
    atomic_json(fn.replace(".bin", ".json"), meta)
    print(json.dumps(meta, indent=1))
    for p in chk.particles:
        o = p.orbit(primary=chk.particles[0]) if p.name != "Sun" else None
        print(f"  {p.name:9s} m={p.m:.4e}  r={p.r:.3e} AU" + (f"  a={o.a:.4f} e={o.e:.4f}" if o else ""))


# =============================================================================
# 碰撞处理 (每个进程一个全局上下文; 回调中绝不抛出异常)
# =============================================================================
COLL = {"log": [], "error": []}


def collision_resolve(simp, c):
    try:
        sim = simp.contents
        na = sim.N_active
        if c.p1 >= na and c.p2 >= na:              # 克隆 vs 克隆 (r=0, 不会发生)
            return 0
        if c.p1 < na and c.p2 < na:                # 两个有质量天体
            p1, p2 = sim.particles[c.p1], sim.particles[c.p2]
            # direct 搜索会把 (A,B) 和 (B,A) 各报告一次, 只记录一次
            pair = {p1.name, p2.name}
            if any(x["type"] == "collision_massive" and x["t"] == sim.t and
                   {x["body1"], x["body2"]} == pair for x in COLL["log"]):
                return 0
            COLL["log"].append({"type": "collision_massive", "t": sim.t,
                                "body1": p1.name, "body2": p2.name,
                                "xv1": [p1.x, p1.y, p1.z, p1.vx, p1.vy, p1.vz],
                                "xv2": [p2.x, p2.y, p2.z, p2.vx, p2.vy, p2.vz]})
            COLL["error"].append("collision_massive")
            sim.stop()                             # 当前步结束后停止积分
            return 0
        ic, ib, out = (c.p2, c.p1, 2) if c.p2 >= na else (c.p1, c.p2, 1)
        p, b = sim.particles[ic], sim.particles[ib]
        o = p.orbit(primary=sim.particles[0])
        dx, dy, dz = p.x - b.x, p.y - b.y, p.z - b.z
        dvx, dvy, dvz = p.vx - b.vx, p.vy - b.vy, p.vz - b.vz
        COLL["log"].append({
            "type": "collision", "t": sim.t, "clone": p.name, "body": b.name,
            "xv_clone": [p.x, p.y, p.z, p.vx, p.vy, p.vz],
            "xv_body": [b.x, b.y, b.z, b.vx, b.vy, b.vz],
            "d_over_R": math.sqrt(dx * dx + dy * dy + dz * dz) / b.r,
            "v_rel": math.sqrt(dvx * dvx + dvy * dvy + dvz * dvz),
            "a": o.a, "e": o.e, "inc": o.inc})
        return out                                  # 只删除克隆
    except Exception as e:
        COLL["error"].append("callback-exception: " + repr(e))
        try:
            simp.contents.stop()
        except Exception:
            pass
        return 0                                    # 出错时绝不删除任何粒子


# =============================================================================
# 单个模拟
# =============================================================================
def setup_integrator(sim, cfg, yf):
    name = cfg["integrator"]
    sim.integrator = name
    sim.dt = cfg["dt"] * yf
    if name in ("trace", "mercurius"):
        sim.integrator.r_crit_hill = cfg["r_crit_hill"]
    if name == "ias15":
        sim.integrator.epsilon = cfg["ias15_epsilon"]


def make_initial(cfg, sim_id):
    """返回 (sim, 克隆名单, 每个跟踪对象的 a0)。"""
    sim = rebound.Simulation(cfg["base"])
    yf = year_factor(sim)
    names = [sim.particles[i].name for i in range(sim.N)]
    if state_hash(sim) != cfg["base_sha256"]:
        raise RuntimeError("base 文件的哈希与 build-base 时不一致!")
    iH = names.index("Haumea")

    # 行星 (及其他矮行星) 的扰动: 模拟 0 不扰动
    if sim_id > 0:
        for i in range(1, sim.N):
            if i != iH:
                perturb_position(sim.particles[i], cfg["planet_perturb"], sim_id, 1_000_000 + i)

    tracked = []
    if cfg["haumea"] == "clones":
        h = sim.particles[iH].copy()
        sim.remove(iH)
        n_active = sim.N
        for k in range(cfg["clones"]):
            p = rebound.Particle(m=0.0, x=h.x, y=h.y, z=h.z, vx=h.vx, vy=h.vy, vz=h.vz)
            if not (sim_id == 0 and k == 0):
                perturb_position(p, cfg["clone_perturb"], sim_id, k)
            sim.add(p)
            sim.particles[-1].r = 0.0
            sim.particles[-1].name = f"H{k:04d}"
            tracked.append(f"H{k:04d}")
        sim.N_active = n_active
        sim.testparticle_type = 0
    else:  # massive: 一个有质量 Haumea, 和克隆用同样的扰动方式
        if not (sim_id == 0):
            perturb_position(sim.particles[iH], cfg["clone_perturb"], sim_id, 0)
        tracked.append("Haumea")
        sim.N_active = sim.N        # 显式设置 (默认 -1 会破坏下面按下标区分克隆的逻辑)

    setup_integrator(sim, cfg, yf)
    sim.collision = "direct"
    sim.collision_resolve = collision_resolve
    a0 = {n: sim.particles[n].orbit(primary=sim.particles[0]).a for n in tracked}
    return sim, tracked, a0


def run_sim(job):
    """进程池调用的入口。任何异常都在这里接住并返回, 不会中断其他任务。"""
    cfg, sim_id = job
    t_start = time.time()
    try:
        return _run_sim(job)
    except Exception:
        tb = traceback.format_exc()
        try:
            d = os.path.join(cfg["outdir"], f"sim_{sim_id:04d}")
            os.makedirs(d, exist_ok=True)
            atomic_json(os.path.join(d, "error.json"), {"sim_id": sim_id, "status": "error", "error": tb})
        except Exception:
            pass
        return {"sim_id": sim_id, "status": "error", "error": tb, "wall_this": time.time() - t_start,
                "wall_total": time.time() - t_start, "frac": float("nan"), "n_alive": None, "n_tracked": None}


def _run_sim(job):
    cfg, sim_id = job
    wall0 = time.time()
    d = os.path.join(cfg["outdir"], f"sim_{sim_id:04d}")
    os.makedirs(os.path.join(d, "chunks"), exist_ok=True)
    f_arc, f_state, f_sum = (os.path.join(d, x) for x in ("archive.bin", "state.json", "summary.json"))
    if os.path.exists(f_sum):
        return {"sim_id": sim_id, "status": "skip"}

    COLL["log"].clear()
    COLL["error"].clear()
    escape_r = cfg["escape_r"]
    tests = milestone_tests(escape_r)

    # ---------------- 新开始 / 续算 ----------------
    if os.path.exists(f_state) and os.path.exists(f_arc):
        st = json.load(open(f_state))
        # 读档时 REBOUND 会提醒重新设置函数指针; 下面已经重新设置 collision_resolve
        import warnings
        warnings.filterwarnings("ignore", message="You have to reset function pointers")
        sa = rebound.Simulationarchive(f_arc)
        if len(sa) > st["n_snap"]:                 # 去掉 state 之后多写的快照
            tmp = f_arc + ".tmp"
            if os.path.exists(tmp):
                os.remove(tmp)
            for i in range(st["n_snap"]):
                sa[i].save_to_file(tmp)
            os.replace(tmp, f_arc)
            sa = rebound.Simulationarchive(f_arc)
        sim = sa[st["n_snap"] - 1]
        sim.collision = "direct"
        sim.collision_resolve = collision_resolve   # 函数指针不会存进文件, 必须重新设置
        for f in glob.glob(os.path.join(d, "chunks", "chunk_*.npz")):
            if int(f[-9:-4]) >= st["next_chunk"]:
                os.remove(f)
        tracked, a0, info = st["tracked"], st["a0"], st["info"]
        events, k_out, n_snap, next_chunk = st["events"], st["k_out"], st["n_snap"], st["next_chunk"]
        E0, maxdE, h_init, wall_prev = st["E0"], st["maxdE"], st["h_init"], st["wall"]
        resumed = True
    else:
        for f in [f_arc, f_state] + glob.glob(os.path.join(d, "chunks", "*")):
            if os.path.exists(f):
                os.remove(f)
        sim, tracked, a0 = make_initial(cfg, sim_id)
        h_init = state_hash(sim)
        info = {n: {"fate": "alive", "t_fate": None, "milestones": {}} for n in tracked}
        events = []
        k_out, n_snap, next_chunk = 0, 0, 0
        E0, maxdE, wall_prev = sim.energy(), 0.0, 0.0
        resumed = False

    yf = year_factor(sim)
    t0 = cfg["t0"] * yf
    t_end = t0 + cfg["tmax"] * yf
    dt_out = cfg["out_steps"] * cfg["dt"] * yf
    if resumed:
        t_now = (sim.t - t0) / yf
        log_line(cfg.get("logfile"), cfg.get("tag", ""),
                 f"sim {sim_id:04d} resume from t = {t_now/1e6:.3f} Myr "
                 f"(integrate {100*t_now/cfg['tmax']:.2f}%, 之前已用 {fmt_dur(wall_prev)})")
    else:
        log_line(cfg.get("logfile"), cfg.get("tag", ""), f"sim {sim_id:04d} start")
    massive_names = [sim.particles[i].name for i in range(sim.N_active)]
    slots = massive_names + tracked                 # 输出数组的固定列顺序
    slot_of = {n: i for i, n in enumerate(slots)}
    nslot = len(slots)
    sun_R = sim.particles[0].r
    Mtot = sum(sim.particles[i].m for i in range(sim.N))
    dtype = np.float64 if cfg["dtype"] == "float64" else np.float32
    rows_t, rows_xv, rows_el = [], [], []

    def record():
        """记录当前状态一行, 同时做逃逸/里程碑/撞太阳检查。返回需要移除的克隆和停止原因。"""
        ps = sim.particles
        sun = ps[0]
        com = sim.com()
        xv = np.full((nslot, 6), np.nan)
        el = np.full((nslot, 6), np.nan)
        remove, stop = [], None
        tyr = (sim.t - t0) / yf
        for i in range(sim.N):
            p = ps[i]
            n = p.name
            j = slot_of[n]
            xv[j] = (p.x, p.y, p.z, p.vx, p.vy, p.vz)
            if i == 0:
                continue
            o = p.orbit(primary=sun)
            el[j] = (o.a, o.e, o.inc, o.Omega, o.omega, o.M)
            rx, ry, rz = p.x - com.x, p.y - com.y, p.z - com.z
            vx, vy, vz = p.vx - com.vx, p.vy - com.vy, p.vz - com.vz
            rb = math.sqrt(rx * rx + ry * ry + rz * rz)
            Eb = 0.5 * (vx * vx + vy * vy + vz * vz) - sim.G * Mtot / rb
            if n in info:
                q = o.a * (1.0 - o.e)
                ms = info[n]["milestones"]
                for key, f in tests:
                    if key not in ms and f(o.a, o.e, q, rb, a0[n]):
                        ms[key] = tyr
                ev = {"t": tyr, "body": n, "r_bary": rb, "E_bary": Eb, "a": o.a, "e": o.e,
                      "q": q, "xv": [p.x, p.y, p.z, p.vx, p.vy, p.vz]}
                if rb > escape_r and Eb > 0.0:
                    events.append(dict(ev, type="escape"))
                    info[n].update(fate="escape", t_fate=tyr)
                    if i >= sim.N_active:
                        remove.append(n)
                    else:
                        stop = "haumea_escape"
                elif q < sun_R and o.e < 1.0 and i >= sim.N_active:
                    events.append(dict(ev, type="sun_q_lt_R"))
                    info[n].update(fate="collision:Sun(q<R)", t_fate=tyr)
                    remove.append(n)
            elif rb > escape_r and Eb > 0.0:      # 行星或其他矮行星逃逸 (不应发生)
                events.append({"type": "escape_massive", "t": tyr, "body": n, "r_bary": rb})
                stop = "massive_escape"
        rows_t.append(tyr)
        rows_xv.append(xv.astype(dtype))
        rows_el.append(el.astype(dtype))
        return remove, stop

    def flush_chunk():
        nonlocal next_chunk
        if not rows_t:
            return
        fn = os.path.join(d, "chunks", f"chunk_{next_chunk:05d}.npz")
        tmp = fn + ".tmp.npz"
        np.savez(tmp, t=np.array(rows_t), xv=np.array(rows_xv), elems=np.array(rows_el))
        os.replace(tmp, fn)
        next_chunk += 1
        rows_t.clear(); rows_xv.clear(); rows_el.clear()

    def checkpoint():
        nonlocal n_snap
        flush_chunk()
        sim.save_to_file(f_arc)
        n_snap += 1
        atomic_json(f_state, {
            "n_snap": n_snap, "next_chunk": next_chunk, "k_out": k_out, "t": sim.t,
            "tracked": tracked, "a0": a0, "info": info, "events": events,
            "E0": E0, "maxdE": maxdE, "h_init": h_init,
            "wall": wall_prev + time.time() - wall0})

    def absorb_collisions():
        for c in COLL["log"]:
            c = dict(c, t=(c["t"] - t0) / yf)
            events.append(c)
            if c["type"] == "collision":
                info[c["clone"]].update(fate=f"collision:{c['body']}", t_fate=c["t"])
            elif "Haumea" in (c.get("body1"), c.get("body2")):
                info["Haumea"].update(fate="collision", t_fate=c["t"])
        COLL["log"].clear()

    status, err = "completed", None
    try:
        if not resumed:
            record()
            checkpoint()
        while sim.t < t_end - 1e-9 * yf:
            sim.integrate(min(t0 + (k_out + 1) * dt_out, t_end), exact_finish_time=0)
            k_out += 1
            absorb_collisions()
            if COLL["error"]:
                status = ("collision_massive" if all(x == "collision_massive" for x in COLL["error"])
                          else "error")
                err = "; ".join(COLL["error"])
                record()
                checkpoint()
                break
            E = sim.energy()
            if not math.isfinite(E):
                raise FloatingPointError(f"能量不是有限值, t={sim.t}")
            maxdE = max(maxdE, abs((E - E0) / E0))
            remove, stop = record()
            for n in remove:
                for i in range(sim.N_active, sim.N):
                    if sim.particles[i].name == n:
                        sim.remove(i)
                        break
            if stop:
                status = stop
                checkpoint()
                break
            if cfg["haumea"] == "clones" and sim.N == sim.N_active:
                status = "all_clones_removed"
                checkpoint()
                break
            if k_out % cfg["ckpt_every"] == 0:
                checkpoint()
        else:
            checkpoint()
    except Exception:
        status, err = "error", traceback.format_exc()     # 完整的错误堆栈
        try:
            flush_chunk()
        except Exception:
            pass

    summary = {
        "sim_id": sim_id, "status": status, "error": err,
        "t_final": (sim.t - t0) / yf, "tmax": cfg["tmax"],
        "init_state_sha256": h_init, "max_rel_dE": maxdE,
        "clones": info, "events": events, "slots": slots,
        "xv_columns": XV_COLUMNS, "elem_columns": ELEM_COLUMNS,
        "n_alive": sum(1 for v in info.values() if v["fate"] == "alive"),
        "wall_s": wall_prev + time.time() - wall0,
    }
    if status == "error":
        atomic_json(os.path.join(d, "error.json"), summary)   # 不写 summary -> 下次会从 checkpoint 续算
    else:
        atomic_json(f_sum, summary)
    return {"sim_id": sim_id, "status": status, "error": err,
            "wall_this": time.time() - wall0, "wall_total": summary["wall_s"],
            "frac": summary["t_final"] / cfg["tmax"],
            "n_alive": summary["n_alive"], "n_tracked": len(info)}


# =============================================================================
# run
# =============================================================================
def cmd_run(a, logfile):
    base_meta = json.load(open(a.base.replace(".bin", ".json")))
    outdir = os.path.join(a.out, a.tag)
    os.makedirs(outdir, exist_ok=True)
    log = lambda msg: log_line(logfile, a.tag, msg)

    n_fma, lib = fma_count()
    env = {"rebound": rebound.__version__, "build": getattr(rebound, "__build__", ""),
           "githash": getattr(rebound, "__githash__", ""), "python": sys.executable,
           "lib": lib, "fma_instructions": n_fma, "machine": platform.machine()}
    log(f"REBOUND {env['rebound']}  FMA 指令数 = {n_fma}  python = {sys.executable}")
    if a.expect_fma == "yes" and not n_fma:
        raise SystemExit("--expect-fma yes, 但当前环境的 librebound 中没有 FMA 指令! 用错了虚拟环境?")
    if a.expect_fma == "no" and n_fma:
        raise SystemExit("--expect-fma no, 但当前环境的 librebound 中有 FMA 指令! 用错了虚拟环境?")

    cfg = {"base": os.path.abspath(a.base), "base_sha256": base_meta["sha256"],
           "bodies": base_meta["bodies"], "t0": base_meta["t0"],
           "integrator": a.integrator, "dt": a.dt, "r_crit_hill": a.r_crit_hill,
           "ias15_epsilon": a.ias15_epsilon, "haumea": a.haumea, "clones": a.clones,
           "clone_perturb": a.clone_perturb, "planet_perturb": a.planet_perturb,
           "tmax": a.tmax, "out_steps": a.out_steps, "ckpt_every": a.ckpt_every,
           "escape_r": a.escape_r, "dtype": a.dtype, "outdir": outdir,
           "tag": a.tag, "logfile": logfile}
    f_cfg = os.path.join(outdir, "config.json")
    if os.path.exists(f_cfg):
        old = json.load(open(f_cfg))
        diff = {k: (old.get(k), v) for k, v in cfg.items()
                if k not in ("outdir", "logfile") and old.get(k) != v}
        if diff:
            raise SystemExit(f"{outdir} 中已有不同参数的计算: {diff}\n请换一个 --tag")
        old_env = json.load(open(os.path.join(outdir, "env.json")))
        if (old_env["rebound"], old_env["fma_instructions"]) != (env["rebound"], env["fma_instructions"]):
            raise SystemExit(f"{outdir} 是用另一个 REBOUND 环境计算的: {old_env}")
    else:
        atomic_json(f_cfg, cfg)
        atomic_json(os.path.join(outdir, "env.json"), env)

    n_track = a.clones if a.haumea == "clones" else 1
    n_body = len(base_meta["names"]) - 1 + n_track
    n_rows = int(a.tmax / (a.out_steps * a.dt)) + 1
    gb = n_rows * n_body * 12 * (8 if a.dtype == "float64" else 4) / 1e9
    log(f"每个模拟约 {n_rows} 行输出 × {n_body} 个天体 -> xv+elems 约 {gb:.2f} GB; "
        f"{a.n_sims} 个模拟共约 {gb * a.n_sims:.1f} GB")

    # 第一次启动的时间 (续算时沿用, elapsed 从这里算起)
    f_prog = os.path.join(outdir, "progress.json")
    if os.path.exists(f_prog):
        started_at = json.load(open(f_prog))["started_at"]
    else:
        started_at = time.time()
        atomic_json(f_prog, {"started_at": started_at, "started": now_str()})

    sims = list(range(a.first_sim, a.first_sim + a.n_sims))
    N = len(sims)
    n_done = sum(os.path.exists(os.path.join(outdir, f"sim_{s:04d}", "summary.json")) for s in sims)
    n_err = 0
    log(f"start: {N} 个任务 (已完成 {n_done}, 本次运行 {N - n_done}), {a.workers} 个进程; "
        f"{a.integrator}, dt = {a.dt} yr, tmax = {a.tmax:g} yr, 每个任务 {n_track} 个"
        f"{'克隆' if a.haumea == 'clones' else '有质量 Haumea'}")

    jobs = [(cfg, s) for s in sims]
    with Pool(processes=a.workers, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(run_sim, jobs):
            if r["status"] == "skip":
                continue
            sid = r["sim_id"]
            elapsed = fmt_dur(time.time() - started_at)
            integ = "?" if r["frac"] != r["frac"] else f"{100 * r['frac']:.2f}%"
            if r["status"] == "error":
                n_err += 1
                log(f"sim {sid:04d} ERROR after {fmt_dur(r['wall_this'])} (integrate {integ})  "
                    f"({n_done}/{N} done, {n_err} error, elapsed {elapsed})\n{r['error']}")
            else:
                n_done += 1
                log(f"sim {sid:04d} done in {fmt_dur(r['wall_total'])} (integrate {integ}, "
                    f"{r['status']}, alive {r['n_alive']}/{r['n_tracked']})  "
                    f"({n_done}/{N}, elapsed {elapsed})")

    log(f"finished: 完成 {n_done}/{N}, 出错 {n_err}, elapsed {fmt_dur(time.time() - started_at)}")
    if n_err:
        raise SystemExit(f"{n_err} 个任务出错 (详见日志)。重新运行同一命令会从 checkpoint 续算这些任务。")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build-base")
    b.add_argument("--source", required=True)
    b.add_argument("--labels", help="源文件中粒子的名字 (按顺序, 逗号分隔); 文件里已有名字时可省略")
    b.add_argument("--bodies", choices=list(BODY_SETS), required=True)
    b.add_argument("--out-dir", default="bases")
    b.add_argument("--force", action="store_true")

    r = sub.add_parser("run")
    r.add_argument("--base", required=True)
    r.add_argument("--tag", required=True, help="构型名, 例如 fma_trace_gd")
    r.add_argument("--out", default="haumea_runs")
    r.add_argument("--expect-fma", choices=["yes", "no", "any"], default="any",
                   help="检查当前环境的库是否含 FMA, 防止用错虚拟环境")
    r.add_argument("--integrator", default="trace", choices=["trace", "mercurius", "ias15", "whfast"])
    r.add_argument("--dt", type=float, default=0.2, help="步长 (yr)")
    r.add_argument("--r-crit-hill", type=float, default=3.0)
    r.add_argument("--ias15-epsilon", type=float, default=1e-9)
    r.add_argument("--haumea", choices=["clones", "massive"], default="clones")
    r.add_argument("--clones", type=int, default=12, help="每个模拟的克隆数")
    r.add_argument("--clone-perturb", type=float, default=1e-12)
    r.add_argument("--planet-perturb", type=float, default=1e-12)
    r.add_argument("--n-sims", type=int, default=44)
    r.add_argument("--first-sim", type=int, default=0)
    r.add_argument("--workers", type=int, default=44)
    r.add_argument("--tmax", type=float, default=1e8, help="积分时长 (yr)")
    r.add_argument("--out-steps", type=int, default=2000, help="每多少步输出一次")
    r.add_argument("--ckpt-every", type=int, default=25, help="每多少次输出做一次 checkpoint")
    r.add_argument("--escape-r", type=float, default=10000.0, help="逃逸距离 (AU, 质心)")
    r.add_argument("--dtype", choices=["float64", "float32"], default="float64")

    a = ap.parse_args()
    if a.cmd == "build-base":
        cmd_build_base(a)
        return
    # run: 所有信息同时打印到终端并写入 <out>/log_<tag>.txt
    os.makedirs(a.out, exist_ok=True)
    logfile = os.path.abspath(os.path.join(a.out, f"log_{a.tag}.txt"))
    try:
        cmd_run(a, logfile)
    except SystemExit as e:
        if e.code not in (0, None):
            log_line(logfile, a.tag, f"STOP: {e.code}")
            sys.exit(1)
    except BaseException:
        log_line(logfile, a.tag, "FATAL:\n" + traceback.format_exc())
        sys.exit(1)


if __name__ == "__main__":
    main()