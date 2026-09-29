#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# 裸子植物 BUSCO 基准库构建（V7：18 物种，EMBOSS 选代表，2307 个单拷贝基因）
# 依赖环境：busco_env（BUSCO/MAFFT/HMMER/AUGUSTUS/OrthoFinder）、organelle（EMBOSS needle）

import os, re, math, glob, gzip, shutil, hashlib, subprocess, argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import defaultdict

import pandas as pd

MAMBA = "/home/yuyunyang/software/micromamba/bin/micromamba"
ORGANELLE_BIN = "/home/yuyunyang/software/micromamba/envs/organelle/bin"
BUSCO_BIN = "/home/yuyunyang/software/micromamba/envs/busco_env/bin"

# 18 个建库物种（taxid + 拉丁名），写进 info/species.info
SPECIES = [
    "3377\tWelwitschia mirabilis", "123604\tCycas panzhihuaensis", "3305\tZamia integrifolia",
    "3311\tGinkgo biloba", "3369\tCryptomeria japonica", "13415\tChamaecyparis obtusa",
    "28977\tCunninghamia lanceolata", "3371\tMetasequoia glyptostroboides", "58046\tPlatycladus orientalis",
    "28982\tTaxodium distichum", "99814\tSequoiadendron giganteum", "13469\tCupressus sempervirens",
    "89191\tFokienia hodginsii", "28978\tGlyptostrobus pensilis", "89481\tPseudotaxus chienii",
    "25629\tTaxus baccata", "58047\tTorreya grandis", "88731\tPinus tabuliformis",
]

N_SPECIES = len(SPECIES)
MAX_COPY = 2       # 每物种最多拷贝数
MAX_TOTAL = 22      # 每个 HOG 总基因数上限
MIN_SP = 17         # 最少覆盖物种数（允许缺 1 个物种）


def run(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)


# ---------------- 步骤1：OrthoFinder ----------------
def orthofinder(proteins_dir, out_dir, threads=16):
    os.makedirs(out_dir, exist_ok=True)
    run(f"{MAMBA} run -n busco_env orthofinder -f {proteins_dir} -t {threads} -M msa -S diamond -o {out_dir}")
    # 产物：{out_dir}/Results_*/Phylogenetic_Hierarchical_Orthogroups/N0.tsv


# ---------------- 步骤2：拷贝数过滤 ----------------
def _count(x):
    if pd.isna(x) or str(x).strip() in ("", "nan"):
        return 0
    return len(str(x).split(", "))


def _load_proteins(proteins_dir):
    seq = {}
    for fa in sorted(Path(proteins_dir).glob("*.faa")):
        cur_id, cur = None, []
        for ln in open(fa):
            if ln.startswith(">"):
                if cur_id:
                    seq[cur_id] = "".join(cur)
                cur_id = ln[1:].split()[0]; cur = []
            else:
                cur.append(ln.strip())
        if cur_id:
            seq[cur_id] = "".join(cur)
    return seq


def filter_hogs(n0_tsv, proteins_dir, out_dir):
    """按 ≤2/≤22/≥17 过滤，输出 sco/natural/lco 三个 list + 每家族 .faa"""
    os.makedirs(out_dir, exist_ok=True)
    df = pd.read_csv(n0_tsv, sep="\t", index_col=0, low_memory=False)
    sp_cols = [c for c in df.columns if c not in ("OG", "Gene Tree Parent Clade")]
    count = df[sp_cols].apply(lambda c: c.map(_count))
    total = count.sum(axis=1)
    present = (count >= 1).sum(axis=1)

    seq = _load_proteins(proteins_dir)

    mask = (count <= MAX_COPY).all(axis=1) & (total <= MAX_TOTAL) & (present >= MIN_SP)
    filt = df[mask]

    sco = filt[(count.loc[filt.index] == 1).all(axis=1) & (present.loc[filt.index] == N_SPECIES)]
    natural = filt[(count.loc[filt.index] <= 1).all(axis=1) & (present.loc[filt.index] >= MIN_SP) & (present.loc[filt.index] < N_SPECIES)]
    lco = filt[~filt.index.isin(sco.index) & ~filt.index.isin(natural.index)]
    print(f"SCO={len(sco)}  natural={len(natural)}  LCO={len(lco)}")

    for subset, tag in ((sco, "sco"), (natural, "natural"), (lco, "lco")):
        with open(f"{out_dir}/{tag}.list", "w") as lst:
            for hog in subset.index:
                lst.write(hog + "\n")
                with open(f"{out_dir}/{hog}.faa", "w") as fo:
                    for sp in sp_cols:
                        genes = str(filt.loc[hog, sp])
                        if pd.isna(genes) or genes.strip() in ("", "nan"):
                            continue
                        for g in genes.split(", "):
                            g = g.strip()
                            if g in seq:
                                fo.write(f">{sp}|{g}\n{seq[g]}\n")


# ---------------- 步骤3：EMBOSS 全局比对选代表（低拷贝单拷贝化） ----------------
ID_RE = re.compile(r"Identity:\s+\d+/\d+\s+\(([\d.]+)%\)")


def _needle_identity(sa, sb):
    fa = f"/tmp/na_{os.getpid()}_{id(sa) % 100000}.fa"
    fb = f"/tmp/nb_{os.getpid()}_{id(sb) % 100000}.fa"
    open(fa, "w").write(f">a\n{sa}\n")
    open(fb, "w").write(f">b\n{sb}\n")
    env = os.environ.copy()
    env["PATH"] = ORGANELLE_BIN + ":" + env.get("PATH", "")
    try:
        r = run(f"{ORGANELLE_BIN}/needle {fa} {fb} gapopen=10 gapextend=0.5 -stdout -brief -aformat pair -auto")
        m = ID_RE.search(r.stdout)
        return float(m.group(1)) if m else None
    except Exception:
        return None
    finally:
        for p in (fa, fb):
            try:
                os.unlink(p)
            except OSError:
                pass


def _emboss_one(hog, hog_dir, out_dir):
    seqs, order = {}, []
    for ln in open(f"{hog_dir}/{hog}.faa"):
        if ln.startswith(">"):
            h = ln[1:].split()[0]; order.append(h); seqs[h] = ""
        else:
            seqs[order[-1]] += ln.strip()
    sp = defaultdict(list)
    for h in order:
        sp[h.split("|")[0]].append(h)

    kept = []
    for members in sp.values():
        if len(members) == 1:
            kept.append(members[0])
        else:
            others = [seqs[h] for h in order if h not in members]
            best, best_score = members[0], -1
            for cand in members:
                scores = [s for s in (_needle_identity(seqs[cand], o) for o in others) if s is not None]
                if not scores:
                    continue
                avg = sum(scores) / len(scores)
                if avg > best_score:
                    best_score, best = avg, cand
            kept.append(best)

    with open(f"{out_dir}/{hog}.faa", "w") as fo:
        for h in kept:
            fo.write(f">{h}\n{seqs[h]}\n")
    return hog


def emboss_representative(hog_dir, out_dir, lco_list, threads=16):
    """把 LCO 家族收敛成每物种 ≤1 条"""
    os.makedirs(out_dir, exist_ok=True)
    hogs = [ln.strip() for ln in open(lco_list) if ln.strip()]
    print(f"LCO 家族 {len(hogs)} 个，开始选代表")
    done = 0
    with ProcessPoolExecutor(max_workers=threads) as ex:
        futs = {ex.submit(_emboss_one, h, hog_dir, out_dir): h for h in hogs}
        for fut in as_completed(futs):
            fut.result(); done += 1
            if done % 200 == 0:
                print(f"  {done}/{len(hogs)}")
    print("选代表完成")


# ---------------- 步骤4：汇总 + MAFFT + hmmbuild + cutoffs ----------------
def _collect_genes(sco_list, natural_list, emboss_dir, hog_dir, out_dir):
    genes = f"{out_dir}/genes"
    os.makedirs(genes, exist_ok=True)
    sco = [l.strip() for l in open(sco_list) if l.strip()]
    natural = [l.strip() for l in open(natural_list) if l.strip()]
    emboss = [Path(f).stem for f in sorted(glob.glob(f"{emboss_dir}/*.faa"))]

    entries = (
        [("SCO", h, f"{hog_dir}/{h}.faa") for h in sorted(sco)]
        + [("natural", h, f"{hog_dir}/{h}.faa") for h in sorted(natural)]
        + [("emboss", h, f"{emboss_dir}/{h}.faa") for h in sorted(emboss)]
    )

    with open(f"{out_dir}/refseq_db.faa", "w") as ref, open(f"{out_dir}/gene_map.tsv", "w") as gm:
        gm.write("gene_id\tsource_type\tsource_name\n")
        for i, (typ, name, fpath) in enumerate(entries, 1):
            gid = f"{i:04d}"
            shutil.copy(fpath, f"{genes}/{gid}.faa")
            ref.write(open(fpath).read())
            gm.write(f"{gid}\t{typ}\t{name}\n")
    print(f"汇总 {len(entries)} 个基因")
    return [f"{i:04d}" for i in range(1, len(entries) + 1)]


def _build_one(gid, genes_dir, mafft_dir, hmm_dir):
    faa = f"{genes_dir}/{gid}.faa"
    mafft = f"{mafft_dir}/{gid}.mafft"
    hmm = f"{hmm_dir}/{gid}.hmm"
    if not (os.path.exists(hmm) and os.path.getsize(hmm) > 0):
        if not (os.path.exists(mafft) and os.path.getsize(mafft) > 0):
            run(f"{MAMBA} run -n busco_env mafft --auto {faa} > {mafft} 2>/dev/null")
        run(f"{MAMBA} run -n busco_env hmmbuild {hmm} {mafft} 2>/dev/null")

    r = run(f"{MAMBA} run -n busco_env hmmsearch --tblout /tmp/hs_{gid}.out {hmm} {faa} 2>/dev/null")
    scores = []
    try:
        for ln in open(f"/tmp/hs_{gid}.out"):
            if ln.strip() and not ln.startswith("#"):
                scores.append(float(ln.split()[5]))
    except FileNotFoundError:
        return gid, "failed"
    if not scores:
        return gid, "no_hit"

    lowest = min(scores) * 0.9
    lens = []
    cur = 0
    for ln in open(faa):
        if ln.startswith(">"):
            if cur:
                lens.append(cur); cur = 0
        else:
            cur += len(ln.strip())
    if cur:
        lens.append(cur)
    n = len(lens); x = sum(lens); y = sum(l * l for l in lens)
    sd = math.sqrt(max(0.0, y / n - (x / n) ** 2))
    return gid, (f"{lowest:.2f}", f"{2 * sd:.2f}", f"{x / n:.2f}")


def build(sco_list, natural_list, emboss_dir, hog_dir, out_dir, threads=16):
    gids = _collect_genes(sco_list, natural_list, emboss_dir, hog_dir, out_dir)
    mafft_dir = f"{out_dir}/mafft"; hmm_dir = f"{out_dir}/hmms"
    os.makedirs(mafft_dir, exist_ok=True); os.makedirs(hmm_dir, exist_ok=True)

    results = {}
    with ProcessPoolExecutor(max_workers=threads) as ex:
        futs = {ex.submit(_build_one, g, f"{out_dir}/genes", mafft_dir, hmm_dir): g for g in gids}
        done = 0
        for fut in as_completed(futs):
            gid, r = fut.result(); results[gid] = r; done += 1
            if done % 200 == 0:
                print(f"  build {done}/{len(gids)}")

    with open(f"{out_dir}/scores_cutoff", "w") as sc, open(f"{out_dir}/lengths_cutoff", "w") as lc:
        for gid in gids:
            r = results[gid]
            if isinstance(r, tuple):
                sc.write(f"{gid}\t{r[0]}\n")
                lc.write(f"{gid}\t0\t{r[1]}\t{r[2]}\n")
            else:
                print(f"[FAIL] {gid}: {r}")
    print("scores_cutoff / lengths_cutoff 完成")


# ---------------- 步骤5：prfl + ancestral + dataset.cfg + 打包 ----------------
def _prfl_one(gid, mafft_dir, prfl_dir):
    p = f"{prfl_dir}/{gid}.prfl"
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return gid, "ok"
    o = run(f"{MAMBA} run -n busco_env bash -c 'perl $CONDA_PREFIX/bin/msa2prfl.pl {mafft_dir}/{gid}.mafft' 2>/dev/null").stdout
    if "[block]" in o and o.strip():
        open(p, "w").write(o); return gid, "ok"
    # msa2prfl 找不到保守 block 时，用 prepareAlign 删 gap 重的序列后重试
    run(f"{MAMBA} run -n busco_env bash -c 'prepareAlign < {mafft_dir}/{gid}.mafft > /tmp/{gid}.prep' 2>/dev/null")
    if os.path.exists(f"/tmp/{gid}.prep") and os.path.getsize(f"/tmp/{gid}.prep") > 0:
        o2 = run(f"{MAMBA} run -n busco_env bash -c 'perl $CONDA_PREFIX/bin/msa2prfl.pl /tmp/{gid}.prep' 2>/dev/null").stdout
        if "[block]" in o2 and o2.strip():
            open(p, "w").write(o2); return gid, "prepareAlign"
    return gid, "FAIL"


def finalize(base_dir, name, pkg_name, tar_out, threads=16):
    gens = f"{base_dir}/genes"; mafft_dir = f"{base_dir}/mafft"; hmm_dir = f"{base_dir}/hmms"
    prfl_dir = f"{base_dir}/prfl"
    os.makedirs(prfl_dir, exist_ok=True)
    gids = sorted(f[:-4] for f in os.listdir(gens) if f.endswith(".faa"))

    # refseq_db.faa 的 header 改成 >基因ID_蛋白ID，BUSCO genome 模式靠它匹配候选蛋白
    with open(f"{base_dir}/refseq_db.faa", "w") as ref:
        for gid in gids:
            for ln in open(f"{gens}/{gid}.faa"):
                if ln.startswith(">"):
                    h = ln[1:].strip()
                    pid = h.split("|")[1] if "|" in h else h
                    ref.write(f">{gid}_{pid}\n")
                else:
                    ref.write(ln)

    fail = []
    with ProcessPoolExecutor(max_workers=threads) as ex:
        futs = {ex.submit(_prfl_one, g, mafft_dir, prfl_dir): g for g in gids}
        for fut in as_completed(futs):
            g, st = fut.result()
            if st == "FAIL":
                fail.append(g)
    print(f"prfl {len(gids) - len(fail)}/{len(gids)}, 失败 {fail[:10]}")

    # ancestral / ancestral_variants
    def _anc(gid):
        a = run(f"{BUSCO_BIN}/hmmemit {hmm_dir}/{gid}.hmm 2>/dev/null").stdout
        open(f"{base_dir}/_anc_{gid}.fa", "w").write("".join(
            f">{gid}\n" if l.startswith(">") else l + "\n" for l in a.split("\n") if l.strip()))
        v = run(f"{BUSCO_BIN}/hmmemit -N 10 {hmm_dir}/{gid}.hmm 2>/dev/null").stdout
        out, idx = [], 0
        for l in v.split("\n"):
            if l.startswith(">"):
                idx += 1; out.append(f">{gid}_{idx}")
            elif l.strip():
                out.append(l)
        open(f"{base_dir}/_var_{gid}.fa", "w").write("\n".join(out) + "\n")

    with ProcessPoolExecutor(max_workers=threads) as ex:
        list(ex.map(_anc, gids))
    for fn, tag in (("ancestral", "_anc_"), ("ancestral_variants", "_var_")):
        with open(f"{base_dir}/{fn}", "w") as f:
            for g in gids:
                f.write(open(f"{base_dir}/{tag}{g}.fa").read())

    # dataset.cfg（name 末尾不能带 _odbXX，BUSCO 离线模式会自动拼 _odb12.2）
    open(f"{base_dir}/dataset.cfg", "w").write(
        f"name={name}\nspecies=gymnosperms\ndomain=eukaryota\n"
        f"creation_date=2026-09-12\nnumber_of_BUSCOs={len(gids)}\nnumber_of_species={N_SPECIES}\n"
        f"max_intron=1600000\nmax_seq_len=2200000\nOrthoDB_version=10.1\n")

    # info / links
    os.makedirs(f"{base_dir}/info", exist_ok=True)
    open(f"{base_dir}/info/species.info", "w").write("\n".join(SPECIES) + "\n")
    gm = {}
    for ln in open(f"{base_dir}/gene_map.tsv"):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 3 and p[0] != "gene_id":
            gm[p[0]] = (p[1], p[2])
    with open(f"{base_dir}/info/ogs.id.info", "w") as og, open(f"{base_dir}/links_to_ODB10.txt", "w") as lk:
        for g in gids:
            typ, src = gm.get(g, ("-", "-"))
            og.write(f"{g}\t{src}\n")
            lk.write(f"{g}\t{typ} from {src}\t-\n")

    # 打包成 tar.gz（目录名 <name>_odb12.2）
    bdir = f"/tmp/pkg_{name}"
    shutil.rmtree(bdir, ignore_errors=True); os.makedirs(bdir)
    with open(f"{base_dir}/refseq_db.faa", "rb") as fi, gzip.open(f"{bdir}/refseq_db.faa.gz", "wb") as fo:
        shutil.copyfileobj(fi, fo)
    md5 = hashlib.md5(open(f"{bdir}/refseq_db.faa.gz", "rb").read()).hexdigest()
    open(f"{bdir}/refseq_db.faa.gz.md5", "w").write(f"{md5}  refseq_db.faa.gz\n")

    pkg = f"{bdir}/{pkg_name}"
    os.makedirs(pkg)
    for item in ("ancestral", "ancestral_variants", "dataset.cfg", "lengths_cutoff", "scores_cutoff", "links_to_ODB10.txt"):
        shutil.copy(f"{base_dir}/{item}", pkg)
    for d in ("hmms", "prfl", "info"):
        shutil.copytree(f"{base_dir}/{d}", f"{pkg}/{d}")
    shutil.copy(f"{bdir}/refseq_db.faa.gz", pkg)
    shutil.copy(f"{bdir}/refseq_db.faa.gz.md5", pkg)
    os.makedirs(os.path.dirname(tar_out), exist_ok=True)
    run(f"tar -czf {tar_out} -C {bdir} {pkg_name}")
    print(f"打包完成: {tar_out} ({os.path.getsize(tar_out) / 1e6:.1f} MB)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="裸子植物 BUSCO 库构建")
    ap.add_argument("--step", required=True, choices=["filter", "emboss", "build", "finalize"])
    ap.add_argument("--n0", help="OrthoFinder N0.tsv")
    ap.add_argument("--proteins", help="18 物种最长转录本蛋白 .faa 目录")
    ap.add_argument("--out", help="输出目录")
    ap.add_argument("--hog_dir", help="filter 输出的 hog 序列目录")
    ap.add_argument("--lco_list", help="LCO 家族 list")
    ap.add_argument("--sco_list"); ap.add_argument("--natural_list")
    ap.add_argument("--emboss_dir", help="EMBOSS 选代表输出目录")
    ap.add_argument("--base", help="build 输出目录（finalize 用）")
    ap.add_argument("--name", help="dataset.cfg name，如 gymnosperm_18sp_v7_emboss")
    ap.add_argument("--pkg", help="打包目录名，如 gymnosperm_18sp_v7_emboss_odb12.2")
    ap.add_argument("--tar_out", help="tar.gz 输出路径")
    a = ap.parse_args()

    if a.step == "filter":
        filter_hogs(a.n0, a.proteins, a.out)
    elif a.step == "emboss":
        emboss_representative(a.hog_dir, a.out, a.lco_list)
    elif a.step == "build":
        build(a.sco_list, a.natural_list, a.emboss_dir, a.hog_dir, a.out)
    elif a.step == "finalize":
        finalize(a.base, a.name, a.pkg, a.tar_out)
