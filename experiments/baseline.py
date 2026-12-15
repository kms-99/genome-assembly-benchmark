"""
DNA 서열 복원(Assembly) 알고리즘 비교
    - Naive Overlap Search (모든 Read 쌍을 직접 비교 → Greedy 병합)
    - De Bruijn Graph      (k-mer 그래프 → Eulerian Path / Contig)

전체 흐름
    1) 가상의 원본 DNA 서열 준비
    2) Short DNA Reads 생성 (선택적으로 Sequencing Error 추가)
    3) 두 알고리즘으로 DNA 복원
    4) 실행 시간 · 메모리 · 정확도 · 확장성 비교 (실험 1~5)

진행할 실험 순서 - (변경 조건)
    1. Read 20, 50, 100, 200개      → 실행 시간 변화
    2. DNA 길이 증가                 → 데이터 규모에 따른 효율
    3. k-mer 길이 변경               → 그래프 구조와 정확도 변화
    4. 반복 DNA 서열 추가            → 복원 정확도 비교
    5. Sequencing Error 추가         → 오류에 대한 알고리즘의 영향
    ※ 조건 값은 아래 '★ 실험 조건 설정 ★' 부분에서 바꾸면 됩니다.

실행 예시
    python dna_assembly.py              # 데모 + 실험 1~5 전부
    python dna_assembly.py --exp 1 3    # 실험 1, 3만
    python dna_assembly.py --trials 1   # 빠르게 (반복 1회)
    python dna_assembly.py --demo       # 작은 예제만
    python dna_assembly.py --quick      # 빠른 실행 (반복 1회, 실험 2 축소)

필요 패키지: matplotlib (그래프 저장용, 없으면 CSV만 저장)
"""

import argparse
import csv
import heapq
import os
import random
import statistics
import time
import tracemalloc
from collections import Counter, defaultdict

BASES = "ACGT"

# ============================================================
# 0. 기본 설정 (가상 DNA / 알고리즘 공통 파라미터)
# ============================================================
VIRTUAL_DNA = {
    "length": 1000,       # 원본 DNA 길이 (bp)
    "gc_content": 0.5,    # GC 비율
    "seed": 42,           # 같은 seed → 항상 같은 DNA
}
READ_LEN = 100            # Read 하나의 길이 (bp)
K = 31                    # De Bruijn Graph 기본 k-mer 길이
MIN_OVERLAP = 20          # Naive 방식에서 인정할 최소 overlap 길이
RESULT_DIR = "results"


# ============================================================
# ★ 실험 조건 설정 ★  (조건을 바꾸고 싶으면 여기만 고치면 됨)
# ============================================================
# 모든 실험의 '고정 조건' (각 실험은 이 중 하나만 바꿔 가며 비교)
BASE_CONDITION = {
    "dna_len": VIRTUAL_DNA["length"],   # DNA 길이
    "n_reads": 200,                     # Read 개수
    "read_len": READ_LEN,               # Read 길이
    "k": K,                             # k-mer 길이
    "repeat_len": 0,                    # 반복 서열 길이 (0 = 반복 없음)
    "repeat_copies": 0,                 # 반복 서열 개수
    "error_rate": 0.0,                  # Sequencing Error 비율
}

# 사용할 알고리즘: ("naive", 옵션) 또는 ("debruijn", 옵션)
#   debruijn 옵션 예) {"k": 51} → k를 51로 고정, {"min_count": 3} → 3회 미만 k-mer 제거(오류 필터)
EXPERIMENTS = {
    1: {
        "title": "Read 개수 변경 → 실행 시간 변화",
        "vary": "n_reads",                       # 변경 조건
        "values": [20, 50, 100, 200],            # 변경 값
        "algorithms": [("naive", {}), ("debruijn", {})],
        "metrics": ["time_s", "memory_kb", "accuracy", "n_contigs"],
    },
    2: {
        "title": "DNA 길이 증가 → 데이터 규모에 따른 효율",
        "vary": "dna_len",
        "values": [500, 1000, 2000, 5000, 10000],
        "coverage": 20,        # Read 개수 = coverage × DNA길이 / Read길이 (규모에 맞춰 같이 증가)
        "algorithms": [("naive", {}), ("debruijn", {})],
        "metrics": ["time_s", "memory_kb", "accuracy", "n_contigs"],
        "logx": True,
    },
    3: {
        "title": "k-mer 길이 변경 → 그래프 구조와 정확도 변화",
        "vary": "k",
        "values": [7, 9, 11, 15, 21, 31, 51, 71],
        "algorithms": [("debruijn", {})],
        "metrics": ["nodes", "edges", "branching_nodes", "accuracy", "n_contigs"],
    },
    4: {
        "title": "반복 DNA 서열 추가 → 복원 정확도 비교",
        "vary": "repeat_len",
        "values": [0, 20, 40, 60, 80, 120, 150],
        "fixed": {"repeat_copies": 4},           # 이 실험에서만 바꾸는 고정 조건
        "algorithms": [("naive", {}), ("debruijn", {}), ("debruijn", {"k": 51})],
        "metrics": ["accuracy", "exact", "n_contigs"],
    },
    5: {
        "title": "Sequencing Error 추가 → 오류에 대한 영향",
        "vary": "error_rate",
        "values": [0.0, 0.001, 0.005, 0.01, 0.02, 0.05],
        "algorithms": [("naive", {}), ("debruijn", {}), ("debruijn", {"min_count": 3})],
        "metrics": ["accuracy", "n_contigs", "time_s"],
    },
}

# 조건/지표 이름 (출력·그래프용)
LABELS = {
    "n_reads": "Number of reads", "dna_len": "DNA length (bp)", "read_len": "Read length",
    "k": "k-mer length", "repeat_len": "Repeat length (bp)", "repeat_copies": "Repeat copies",
    "error_rate": "Sequencing error rate",
    "time_s": "Time (s)", "memory_kb": "Peak memory (KB)", "accuracy": "Accuracy (%)",
    "exact": "Exact recovery rate", "n_contigs": "# contigs", "nodes": "# nodes",
    "edges": "# edges", "branching_nodes": "# branching nodes",
}
KOR = {
    "n_reads": "Read 개수", "dna_len": "DNA 길이", "read_len": "Read 길이", "k": "k-mer 길이",
    "repeat_len": "반복 서열 길이", "repeat_copies": "반복 서열 개수", "error_rate": "오류 비율",
}


# ============================================================
# 1. 가상의 원본 DNA 서열 준비
# ============================================================
def generate_dna(length, gc_content=0.5, seed=None):
    """GC 비율을 맞춘 무작위 DNA 서열 생성"""
    rng = random.Random(seed)
    at, gc = (1 - gc_content) / 2, gc_content / 2
    return "".join(rng.choices(BASES, weights=[at, gc, gc, at], k=length))


def insert_repeats(dna, repeat_len, copies, seed=None):
    """
    DNA 안에 같은 서열(repeat unit)을 copies번 덮어써서 반복 구간을 만든다.
    (삽입이 아니라 '치환'이라 전체 길이는 그대로 유지 → 공정한 비교)
    """
    if copies <= 0:
        return dna, None
    rng = random.Random(seed)
    unit = generate_dna(repeat_len, seed=rng.randint(0, 10**9))
    seg = len(dna) // copies
    if seg < repeat_len + 2:
        raise ValueError("DNA가 너무 짧아 반복 서열을 넣을 수 없습니다.")
    dna = list(dna)
    for c in range(copies):
        pos = c * seg + rng.randint(1, seg - repeat_len - 1)
        dna[pos:pos + repeat_len] = unit
    return "".join(dna), unit


def build_virtual_dna(length=None, repeat_len=0, copies=0, seed=None):
    """실험에서 사용하는 가상 DNA (기본 설정 + 선택적 반복 서열)"""
    length = length or VIRTUAL_DNA["length"]
    seed = VIRTUAL_DNA["seed"] if seed is None else seed
    dna = generate_dna(length, VIRTUAL_DNA["gc_content"], seed)
    if copies > 0:
        dna, _ = insert_repeats(dna, repeat_len, copies, seed + 1)
    return dna


def save_fasta(seq, path, name="virtual_dna"):
    with open(path, "w") as f:
        f.write(f">{name} length={len(seq)}\n")
        for i in range(0, len(seq), 70):
            f.write(seq[i:i + 70] + "\n")


# ============================================================
# 2. Short DNA Reads 생성
# ============================================================
def generate_reads(dna, n_reads, read_len=READ_LEN, error_rate=0.0, seed=None):
    """
    원본 DNA의 무작위 위치에서 read_len 길이 조각을 n_reads개 잘라낸다.
    - 양 끝이 복원될 수 있도록 첫 read는 시작, 두 번째 read는 끝에서 자른다.
    - error_rate > 0 이면 각 염기를 그 확률로 다른 염기로 바꾼다 (치환 오류).
    """
    rng = random.Random(seed)
    max_start = len(dna) - read_len
    starts = [rng.randint(0, max_start) for _ in range(n_reads)]
    if n_reads >= 2:
        starts[0], starts[1] = 0, max_start
    reads = []
    for s in starts:
        r = list(dna[s:s + read_len])
        if error_rate > 0:
            for i in range(read_len):
                if rng.random() < error_rate:
                    r[i] = rng.choice([b for b in BASES if b != r[i]])
        reads.append("".join(r))
    rng.shuffle(reads)  # 순서 정보가 없도록 섞기
    return reads


# ============================================================
# 3-1. Naive Overlap Search
# ============================================================
def overlap_len(a, b, min_len):
    """a의 접미사(suffix) == b의 접두사(prefix)인 가장 긴 길이 (min_len 미만이면 0)"""
    start = 0
    seed = b[:min_len]
    while True:
        start = a.find(seed, start)
        if start == -1:
            return 0
        if b.startswith(a[start:]):
            return len(a) - start
        start += 1


def naive_overlap_assembly(reads, min_overlap=MIN_OVERLAP):
    """
    1) 다른 read에 완전히 포함된 read 제거
    2) 모든 (i, j) 쌍의 overlap을 직접 계산  → O(n² · L)
    3) overlap이 가장 큰 쌍부터 합치기 (Greedy)
    4) 합친 서열과 나머지 서열의 overlap 다시 계산
    """
    uniq = sorted(set(reads), key=len, reverse=True)
    contigs = []
    for r in uniq:
        if not any(r in c for c in contigs):
            contigs.append(r)

    alive = dict(enumerate(contigs))
    next_id = len(contigs)
    heap = []
    comparisons = 0

    for i, a in alive.items():
        for j, b in alive.items():
            if i != j:
                comparisons += 1
                o = overlap_len(a, b, min_overlap)
                if o:
                    heapq.heappush(heap, (-o, i, j))

    while heap:
        neg_o, i, j = heapq.heappop(heap)
        if i not in alive or j not in alive:
            continue  # 이미 다른 서열과 합쳐진 경우
        merged = alive.pop(i) + alive.pop(j)[-neg_o:]
        for key in [key for key, s in alive.items() if s in merged]:
            del alive[key]
        nid, next_id = next_id, next_id + 1
        for key, s in alive.items():
            comparisons += 2
            o1 = overlap_len(merged, s, min_overlap)
            if o1:
                heapq.heappush(heap, (-o1, nid, key))
            o2 = overlap_len(s, merged, min_overlap)
            if o2:
                heapq.heappush(heap, (-o2, key, nid))
        alive[nid] = merged

    result = sorted(alive.values(), key=len, reverse=True)
    return {
        "sequence": result[0] if result else "",
        "contigs": result,
        "info": {"comparisons": comparisons},
    }


# ============================================================
# 3-2. De Bruijn Graph
# ============================================================
def build_debruijn_graph(reads, k, min_count=1):
    """
    k-mer 하나 = 간선(edge), (k-1)-mer = 노드(node)
    min_count: 이 횟수 미만으로 등장한 k-mer는 오류로 보고 버림 (오류 보정)
    """
    counts = Counter()
    for r in reads:
        for i in range(len(r) - k + 1):
            counts[r[i:i + k]] += 1

    graph = defaultdict(list)
    indeg, outdeg = Counter(), Counter()
    for kmer, c in counts.items():
        if c < min_count:
            continue
        u, v = kmer[:-1], kmer[1:]
        graph[u].append(v)
        outdeg[u] += 1
        indeg[v] += 1
    nodes = set(graph) | set(indeg)
    return graph, nodes, indeg, outdeg, len(counts)


def _is_connected(graph, nodes):
    """방향 무시하고 하나로 연결되어 있는지"""
    if not nodes:
        return False
    undirected = defaultdict(list)
    for u, vs in graph.items():
        for v in vs:
            undirected[u].append(v)
            undirected[v].append(u)
    start = next(iter(nodes))
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for v in undirected[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == len(nodes)


def _eulerian_start(nodes, indeg, outdeg):
    """Eulerian Path 조건을 만족하면 시작 노드 반환, 아니면 None"""
    start = end = None
    for v in nodes:
        diff = outdeg[v] - indeg[v]
        if diff == 1:
            if start is not None:
                return None
            start = v
        elif diff == -1:
            if end is not None:
                return None
            end = v
        elif diff != 0:
            return None
    if start is None:  # Eulerian Cycle (모든 노드 균형) → 아무 데서나 시작
        start = min(v for v in nodes if outdeg[v] > 0)
    return start


def _eulerian_path(graph, start):
    """Hierholzer 알고리즘"""
    adj = {u: list(vs) for u, vs in graph.items()}
    stack, path = [start], []
    while stack:
        u = stack[-1]
        if adj.get(u):
            stack.append(adj[u].pop())
        else:
            path.append(stack.pop())
    return path[::-1]


def _maximal_nonbranching_paths(graph, nodes, indeg, outdeg):
    """그래프가 갈라지는 지점에서 끊어 contig들을 만든다"""
    def one_in_one_out(v):
        return indeg[v] == 1 and outdeg[v] == 1

    paths, used = [], set()
    for v in nodes:
        if not one_in_one_out(v) and outdeg[v] > 0:
            for w in graph[v]:
                path = [v, w]
                while one_in_one_out(w):
                    used.add(w)
                    w = graph[w][0]
                    path.append(w)
                paths.append(path)
    for v in nodes:  # 고립된 순환(cycle)
        if one_in_one_out(v) and v not in used:
            cycle, w = [v], graph[v][0]
            used.add(v)
            while w != v:
                used.add(w)
                cycle.append(w)
                w = graph[w][0]
            cycle.append(v)
            paths.append(cycle)
    return paths


def _path_to_seq(path):
    return path[0] + "".join(node[-1] for node in path[1:])


def debruijn_assembly(reads, k=K, min_count=1):
    graph, nodes, indeg, outdeg, n_kmers = build_debruijn_graph(reads, k, min_count)
    n_edges = sum(outdeg.values())
    branching = sum(1 for v in nodes if indeg[v] > 1 or outdeg[v] > 1)
    info = {"nodes": len(nodes), "edges": n_edges, "branching_nodes": branching,
            "distinct_kmers": n_kmers, "eulerian": False}
    if n_edges == 0:
        return {"sequence": "", "contigs": [], "info": info}

    start = _eulerian_start(nodes, indeg, outdeg)
    if start is not None and _is_connected(graph, nodes):
        contigs = [_path_to_seq(_eulerian_path(graph, start))]
        info["eulerian"] = True
    else:
        paths = _maximal_nonbranching_paths(graph, nodes, indeg, outdeg)
        contigs = sorted((_path_to_seq(p) for p in paths), key=len, reverse=True)
    return {"sequence": contigs[0], "contigs": contigs, "info": info}


# ============================================================
# 4. 평가 (정확도 / 시간 / 메모리)
# ============================================================
def edit_distance(a, b):
    """Levenshtein 거리 (Myers/Hyyrö 비트 병렬 알고리즘, 긴 서열도 빠름)"""
    if len(a) < len(b):
        a, b = b, a
    m = len(b)
    if m == 0:
        return len(a)
    peq = defaultdict(int)
    for i, c in enumerate(b):
        peq[c] |= 1 << i
    mask, high = (1 << m) - 1, 1 << (m - 1)
    pv, mv, score = mask, 0, m
    for c in a:
        eq = peq[c]
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | ~(xh | pv)
        mh = pv & xh
        if ph & high:
            score += 1
        elif mh & high:
            score -= 1
        ph = (ph << 1) | 1
        mh = mh << 1
        pv = (mh | ~(xv | ph)) & mask
        mv = ph & xv & mask
    return score


def accuracy(original, assembled):
    """정확도(%) = (1 - 편집거리 / 더 긴 서열 길이) × 100"""
    if not assembled:
        return 0.0
    return (1 - edit_distance(original, assembled) / max(len(original), len(assembled))) * 100


def measure(func, *args, measure_memory=True, **kwargs):
    """
    실행 시간과 최대 메모리 사용량 측정
    - 시간: tracemalloc 없이 따로 잰다 (tracemalloc은 실행을 3배 이상 느리게 함)
    - 메모리: measure_memory=True일 때만 한 번 더 실행해서 잰다
    """
    t0 = time.perf_counter()
    result = func(*args, **kwargs)
    elapsed = time.perf_counter() - t0

    peak_kb = None
    if measure_memory:
        tracemalloc.start()
        func(*args, **kwargs)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        peak_kb = peak / 1024
    return result, elapsed, peak_kb


def evaluate(name, func, original, reads, measure_memory=True, **kwargs):
    res, t, mem = measure(func, reads, measure_memory=measure_memory, **kwargs)
    return {
        "algorithm": name,
        "time_s": t,
        "memory_kb": mem,
        "accuracy": accuracy(original, res["sequence"]),
        "exact": res["sequence"] == original,
        "n_contigs": len(res["contigs"]),
        "assembled_len": len(res["sequence"]),
        **res["info"],
    }


def average_rows(rows):
    """같은 조건의 여러 반복(trial) 결과를 평균"""
    out = dict(rows[0])
    for key, val in rows[0].items():
        if isinstance(val, bool):
            out[key] = sum(r[key] for r in rows) / len(rows)  # 완전 복원 비율
        elif isinstance(val, (int, float)):
            vals = [r[key] for r in rows if r[key] is not None]
            out[key] = statistics.mean(vals)
    return out


# ============================================================
# 5. 실험 실행 (EXPERIMENTS 설정대로 조건을 바꿔 가며 반복)
# ============================================================
def algorithm_label(kind, opts, cond):
    if kind == "naive":
        return "Naive Overlap"
    k = opts.get("k", cond["k"])
    label = f"De Bruijn (k={k}"
    if opts.get("min_count", 1) > 1:
        label += f", filter≥{opts['min_count']}"
    return label + ")"


def run_one(kind, opts, cond, trial):
    """조건 하나 + 알고리즘 하나를 1회 실행"""
    seed = VIRTUAL_DNA["seed"] + trial
    dna = build_virtual_dna(cond["dna_len"], cond["repeat_len"], cond["repeat_copies"], seed)
    reads = generate_reads(dna, cond["n_reads"], cond["read_len"], cond["error_rate"], seed=1000 + trial)
    if kind == "naive":
        func, kw = naive_overlap_assembly, {"min_overlap": opts.get("min_overlap", MIN_OVERLAP)}
    else:
        func, kw = debruijn_assembly, {"k": opts.get("k", cond["k"]),
                                       "min_count": opts.get("min_count", 1)}
    # 메모리는 첫 번째 반복에서만 측정 (시간 절약)
    return evaluate(algorithm_label(kind, opts, cond), func, dna, reads,
                    measure_memory=(trial == 0), **kw)


def print_conditions(exp_no, cfg):
    fixed = {**BASE_CONDITION, **cfg.get("fixed", {})}
    vary = cfg["vary"]
    print("\n" + "=" * 70)
    print(f"[실험 {exp_no}] {cfg['title']}")
    print(f"   변경 조건 : {KOR[vary]} = {cfg['values']}")
    shown = []
    for key, val in fixed.items():
        if key == vary or (key == "n_reads" and "coverage" in cfg):
            continue
        if key == "repeat_copies" and fixed["repeat_len"] == 0 and vary != "repeat_len":
            continue
        shown.append(f"{KOR[key]}={val}")
    if "coverage" in cfg:
        shown.append(f"coverage={cfg['coverage']}x (Read 개수 자동 계산)")
    print(f"   고정 조건 : {', '.join(shown)}")
    print("=" * 70)


def run_experiment(exp_no, trials):
    cfg = EXPERIMENTS[exp_no]
    print_conditions(exp_no, cfg)
    rows = []
    for value in cfg["values"]:
        cond = {**BASE_CONDITION, **cfg.get("fixed", {}), cfg["vary"]: value}
        if "coverage" in cfg:
            cond["n_reads"] = cfg["coverage"] * cond["dna_len"] // cond["read_len"]
        if cond["repeat_len"] == 0:
            cond["repeat_copies"] = 0
        print(f" ▶ {KOR[cfg['vary']]} = {value}  (DNA {cond['dna_len']}bp, Read {cond['n_reads']}개)")
        for kind, opts in cfg["algorithms"]:
            trial_rows = []
            for t in range(trials):
                print(f"   {algorithm_label(kind, opts, cond):<26} 실행 중... ({t + 1}/{trials})",
                      end="\r", flush=True)
                trial_rows.append(run_one(kind, opts, cond, t))
            row = average_rows(trial_rows)
            row.update({key: cond[key] for key in BASE_CONDITION})
            if kind == "debruijn":
                row["k"] = opts.get("k", cond["k"])
            row["x"] = value
            rows.append(row)
            print(f"   {row['algorithm']:<26} 시간 {row['time_s']:.4f}s | 메모리 {row['memory_kb']:8.1f}KB | "
                  f"정확도 {row['accuracy']:6.2f}% | 완전복원 {row['exact'] * 100:5.1f}% | "
                  f"contig {row['n_contigs']:.1f}")
    return rows


# ============================================================
# 6. 결과 저장 (CSV + 그래프)
# ============================================================
def save_csv(rows, path):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def plot_experiment(rows, x_key, x_label, metrics, title, path, logx=False):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("   (matplotlib이 없어 그래프는 건너뜁니다)")
        return
    algos = list(dict.fromkeys(r["algorithm"] for r in rows))
    fig, axes = plt.subplots(1, len(metrics), figsize=(5 * len(metrics), 4))
    if len(metrics) == 1:
        axes = [axes]
    for ax, (key, label) in zip(axes, metrics):
        for a in algos:
            sub = [r for r in rows if r["algorithm"] == a]
            ax.plot([r[x_key] for r in sub], [r[key] for r in sub], marker="o", label=a)
        ax.set_xlabel(x_label)
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
        if logx:
            ax.set_xscale("log")
        ax.legend(fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run_experiments(selected, trials):
    os.makedirs(RESULT_DIR, exist_ok=True)
    for e in selected:
        cfg = EXPERIMENTS[e]
        rows = run_experiment(e, trials)
        save_csv(rows, os.path.join(RESULT_DIR, f"exp{e}.csv"))
        plot_experiment(rows, "x", LABELS[cfg["vary"]],
                        [(m, LABELS[m]) for m in cfg["metrics"]],
                        f"Exp{e}: {LABELS[cfg['vary']]}",
                        os.path.join(RESULT_DIR, f"exp{e}.png"), cfg.get("logx", False))
        print(f"   → {RESULT_DIR}/exp{e}.csv, exp{e}.png 저장")


# ============================================================
# 7. 작은 예제 (동작 확인용)
# ============================================================
def demo():
    print("=" * 70)
    print("[데모] 작은 가상 DNA로 두 알고리즘 동작 확인")
    print("=" * 70)
    dna = generate_dna(60, seed=7)
    reads = generate_reads(dna, n_reads=15, read_len=20, seed=1)
    print(f"원본 DNA ({len(dna)}bp): {dna}")
    print("Reads:")
    for r in reads:
        print("   ", r)
    for name, func, kw in [("Naive Overlap", naive_overlap_assembly, {"min_overlap": 5}),
                           ("De Bruijn (k=8)", debruijn_assembly, {"k": 8})]:
        res = func(reads, **kw)
        print(f"\n{name} 결과: {res['sequence']}")
        print(f"   일치 여부: {res['sequence'] == dna} | 정확도: {accuracy(dna, res['sequence']):.2f}%"
              f" | contig 수: {len(res['contigs'])} | 정보: {res['info']}")

    os.makedirs(RESULT_DIR, exist_ok=True)
    virtual = build_virtual_dna()
    save_fasta(virtual, os.path.join(RESULT_DIR, "virtual_dna.fasta"))
    gc = (virtual.count("G") + virtual.count("C")) / len(virtual) * 100
    print(f"\n실험용 가상 DNA: {len(virtual)}bp, GC {gc:.1f}%, seed={VIRTUAL_DNA['seed']}")
    print(f"   앞 60bp: {virtual[:60]}...")
    print(f"   → {RESULT_DIR}/virtual_dna.fasta 저장")


def main():
    parser = argparse.ArgumentParser(description="Naive Overlap vs De Bruijn Graph DNA Assembly")
    parser.add_argument("--exp", type=int, nargs="*", default=list(EXPERIMENTS),
                        help="실행할 실험 번호 (예: --exp 1 3)")
    parser.add_argument("--trials", type=int, default=3, help="조건당 반복 횟수 (평균 계산)")
    parser.add_argument("--demo", action="store_true", help="작은 예제만 실행")
    parser.add_argument("--quick", action="store_true",
                        help="빠른 실행 (반복 1회, 실험 2는 5000bp까지)")
    args = parser.parse_args()

    if args.quick:
        args.trials = 1
        EXPERIMENTS[2]["values"] = [v for v in EXPERIMENTS[2]["values"] if v <= 5000]

    demo()
    if not args.demo:
        run_experiments(args.exp, args.trials)
        print("\n모든 실험 완료!")


if __name__ == "__main__":
    main()