
import csv
import random
import bisect
import os
import re
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from collections import defaultdict
from scipy.stats import fisher_exact

# Optional ML dependencies used by the region-overlap predictor
try:
    import pandas as pd
    import numpy as np
    from sklearn.model_selection import StratifiedKFold
    try:
        from sklearn.model_selection import StratifiedGroupKFold
    except ImportError:  # scikit-learn < 1.1
        StratifiedGroupKFold = None
    from sklearn.base import clone
    from sklearn.compose import ColumnTransformer
    from sklearn.pipeline import Pipeline
    from sklearn.impute import SimpleImputer
    from sklearn.preprocessing import OneHotEncoder, StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.ensemble import GradientBoostingClassifier
    from sklearn.metrics import (
        balanced_accuracy_score, accuracy_score, precision_score, recall_score,
        f1_score, roc_auc_score, average_precision_score, confusion_matrix
    )
    ML_AVAILABLE = True
except ImportError:
    ML_AVAILABLE = False

APP_TITLE = "Genomic Mutation Annotation Tool"


# --------------------------------------------------
# Coordinate and BED/TSV utilities
# --------------------------------------------------

def norm_chr(chrom):
    chrom = str(chrom).strip()
    return chrom if chrom.lower().startswith("chr") else "chr" + chrom


def read_bed(path):
    """Read BED/TSV or CSV intervals using 0-based, half-open coordinates.

    Required first three columns: chromosome, start, end. Header rows and
    malformed records are skipped. Extra columns are preserved.
    """
    rows = []
    ext = os.path.splitext(path)[1].lower()

    with open(path, encoding="utf-8-sig", errors="replace", newline="") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue

            if ext == ".csv":
                fields = next(csv.reader([line]))
            elif "\t" in line:
                fields = line.split("\t")
            else:
                fields = line.split()

            if len(fields) < 3:
                continue
            try:
                chrom = norm_chr(fields[0])
                start = int(fields[1])
                end = int(fields[2])
            except (ValueError, IndexError):
                continue  # header or malformed record

            if not chrom or start < 0 or end <= start:
                continue
            rows.append({"chrom": chrom, "start": start, "end": end,
                         "fields": fields})
    return rows


class IntervalIndex:
    """Chromosome interval index with bisect + prefix-max-end pruning."""

    def __init__(self, rows):
        self.data = {}
        for row in rows:
            self.data.setdefault(row["chrom"], []).append(row)
        self.starts = {}
        self.prefix_max_end = {}
        for chrom, intervals in self.data.items():
            intervals.sort(key=lambda x: x["start"])
            self.starts[chrom] = [x["start"] for x in intervals]
            maxima = []
            maximum = -1
            for interval in intervals:
                maximum = max(maximum, interval["end"])
                maxima.append(maximum)
            self.prefix_max_end[chrom] = maxima

    def find(self, chrom, start, end):
        """Return all intervals overlapping [start, end)."""
        chrom = norm_chr(chrom)
        intervals = self.data.get(chrom, [])
        if not intervals or end <= start:
            return []
        starts = self.starts[chrom]
        prefix = self.prefix_max_end[chrom]
        i = bisect.bisect_left(starts, end) - 1
        hits = []
        # Walk backward only while an earlier interval could extend past start.
        while i >= 0 and prefix[i] > start:
            row = intervals[i]
            if row["end"] > start:
                hits.append(row)
            i -= 1
        hits.reverse()
        return hits


def overlap_details(index, chrom, start, end):
    hits = index.find(chrom, start, end)

    if not hits:
        return "NO", ""

    details = [
        "|".join(row["fields"][3:]) or
        f'{row["start"]}-{row["end"]}'
        for row in hits[:10]
    ]

    if len(hits) > 10:
        details.append(f"... {len(hits) - 10} more")

    return "YES", "; ".join(details)


def load_mutations(path):
    """Load legacy or allele-aware mutation BED files.

    Legacy layout: chr, start, end, gene, cancer_type, count.
    Allele-aware layout: chr, start, end, REF, ALT, gene, cancer_type, count.
    Coordinates must be 0-based, half-open BED intervals.
    """
    mutations = []

    for row in read_bed(path):
        f = row["fields"]
        is_allele_aware = (
            len(f) >= 8
            and str(f[3]).upper() in {"A", "C", "G", "T"}
            and str(f[4]).upper() in {"A", "C", "G", "T"}
        )
        if is_allele_aware:
            ref, alt = str(f[3]).upper(), str(f[4]).upper()
            gene = f[5]
            cancer_type = f[6]
            count = f[7]
        else:
            ref = alt = ""
            gene = f[3] if len(f) > 3 else ""
            cancer_type = f[4] if len(f) > 4 else ""
            count = f[5] if len(f) > 5 else ""

        mutations.append({
            "Chromosome": row["chrom"],
            "Start_0based": row["start"],
            "End_0based": row["end"],
            "Position_1based": row["start"] + 1,
            "Gene": gene,
            "Cancer_type": cancer_type,
            "Count": count,
            "Ref": ref,
            "Alt": alt,
            "Candidate_match": "YES"
        })

    return mutations


def load_clinvar_pathogenic_snvs(path):
    """Load pathogenic/likely pathogenic ClinVar SNVs from BED/CSV/TSV or VCF(.gz).

    BED/CSV/TSV: first three columns are chromosome, start0, end0. If a
    header exists, recognized chromosome/position columns are also supported.
    VCF: GRCh38, 1-based POS; SNVs only; ClinVar CLNSIG must be
    Pathogenic or Likely_pathogenic (or equivalent).
    """
    import gzip
    mutations = []
    lower = path.lower()
    if lower.endswith(('.vcf', '.vcf.gz')):
        opener = gzip.open if lower.endswith('.gz') else open
        with opener(path, 'rt', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if not line or line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) < 8:
                    continue
                chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]
                info_map = {}
                for item in info.split(';'):
                    if '=' in item:
                        k, v = item.split('=', 1); info_map[k] = v
                sig = info_map.get('CLNSIG', '').lower().replace(' ', '_')
                if not any(x in sig for x in ('pathogenic', 'likely_pathogenic')):
                    continue
                if len(ref) != 1 or len(alt) != 1 or alt in ('.', '*'):
                    continue
                try: pos1 = int(pos)
                except ValueError: continue
                start0 = pos1 - 1
                mutations.append({"Chromosome": norm_chr(chrom), "Start_0based": start0,
                    "End_0based": start0 + 1, "Position_1based": pos1,
                    "Gene": info_map.get('GENEINFO', '').split(':')[0],
                    "Cancer_type": "ClinVar pathogenic SNV", "Count": 1,
                    "Candidate_match": "YES", "ClinVar_ID": vid,
                    "Ref": ref, "Alt": alt})
        return mutations

    # Interval files (BED/CSV/TSV) are interpreted as already filtered to
    # pathogenic SNVs by the user; BED coordinates must be 0-based half-open.
    rows = read_bed(path)
    for row in rows:
        f = row['fields']
        mutations.append({"Chromosome": row['chrom'], "Start_0based": row['start'],
            "End_0based": row['end'], "Position_1based": row['start'] + 1,
            "Gene": f[3] if len(f) > 3 else "",
            "Cancer_type": "ClinVar pathogenic SNV", "Count": 1,
            "Candidate_match": "YES"})
    return mutations


def annotate(mutations, reg_index, rbp_index, tss_index):
    results = []

    for i, mutation in enumerate(mutations, 1):
        chrom = mutation["Chromosome"]
        start = mutation["Start_0based"]
        end = mutation["End_0based"]

        reg, reg_details = overlap_details(
            reg_index, chrom, start, end
        )
        rbp, rbp_details = overlap_details(
            rbp_index, chrom, start, end
        )
        tss, tss_details = overlap_details(
            tss_index, chrom, start, end
        )

        if reg == "YES" and rbp == "YES":
            category = "Both regulatory + RBP"
        elif reg == "YES":
            category = "Regulatory only"
        elif rbp == "YES":
            category = "RBP only"
        else:
            category = "Neither"

        results.append({
            "Record_ID": f"VAR_{i:04d}",
            "Candidate_match": mutation.get("Candidate_match", "YES"),
            "Manual_lookup": mutation.get("Manual_lookup", "NO"),
            **mutation,
            "TSS_overlap": tss,
            "TSS_count": len(tss_index.find(chrom, start, end)) if tss_index is not None else 0,
            "TSS_details": tss_details,
            "RegulomeDB_overlap": reg,
            "RegulomeDB_details": reg_details,
            "Common_RBP_overlap": rbp,
            "Common_RBP_details": rbp_details,
            "Overlap_category": category
        })

    return results


# --------------------------------------------------
# ClinVar region-occupancy Fisher analysis (matches the user's original script)
# --------------------------------------------------
def clinvar_region_fisher(clinvar_mutations, observed_regions, control_regions, feature):
    """Original region-occupancy Fisher test using ClinVar SNVs.

    Normalize GUI ClinVar records (Chromosome/Start_0based/End_0based)
    into IntervalIndex keys (chrom/start/end). Counts each observed/control
    region once if any ClinVar SNV overlaps it. Coverage counts are reported
    separately and are not the Fisher contingency table.
    """
    if not clinvar_mutations or not observed_regions or not control_regions:
        raise ValueError("ClinVar Fisher requires ClinVar SNVs and observed/control regions.")

    normalized = []
    seen_clinvar = set()
    for v in clinvar_mutations:
        chrom = v.get("chrom", v.get("Chromosome"))
        start = v.get("start", v.get("Start_0based"))
        end = v.get("end", v.get("End_0based"))
        if chrom is None or start is None or end is None:
            continue
        try:
            start, end = int(start), int(end)
            chrom = norm_chr(chrom)
        except (TypeError, ValueError):
            continue
        if start < 0 or end <= start:
            continue
        key = (chrom, start, end)
        if key in seen_clinvar:
            continue
        seen_clinvar.add(key)
        normalized.append({"chrom": chrom, "start": start, "end": end})
    if not normalized:
        raise ValueError("ClinVar file has no valid chromosome/start/end records.")

    clinvar_index = IntervalIndex(normalized)
    def occupied(region_rows):
        return sum(1 for r in region_rows if clinvar_index.find(
            norm_chr(r["chrom"]), int(r["start"]), int(r["end"])))

    a, n_obs = occupied(observed_regions), len(observed_regions)
    c, n_ctrl = occupied(control_regions), len(control_regions)
    if n_obs == 0 or n_ctrl == 0:
        raise ValueError("Observed or control region dataset is empty.")
    table = [[a, n_obs-a], [c, n_ctrl-c]]
    odds, p2 = fisher_exact(table, alternative="two-sided")
    _, p_enrich = fisher_exact(table, alternative="greater")

    obs_idx, ctrl_idx = IntervalIndex(observed_regions), IntervalIndex(control_regions)
    covered_obs = sum(bool(obs_idx.find(v["chrom"], v["start"], v["end"])) for v in normalized)
    covered_ctrl = sum(bool(ctrl_idx.find(v["chrom"], v["start"], v["end"])) for v in normalized)
    return {
        "Feature": feature, "Observed_dataset": "ClinVar pathogenic SNVs",
        "Observed_n": n_obs, "Observed_overlap": a,
        "Observed_rate_percent": 100*a/n_obs,
        "Control_n": n_ctrl, "Control_overlap": c,
        "Control_rate_percent": 100*c/n_ctrl,
        "Contingency_table": table, "Odds_ratio": odds,
        "Two_sided_p_value": p2, "One_sided_p_value": p_enrich,
        "ClinVar_unique_SNVs": len(normalized),
        "ClinVar_SNVs_overlapping_observed_regions": covered_obs,
        "ClinVar_SNVs_overlapping_control_regions": covered_ctrl,
    }


# --------------------------------------------------
# Leave-out, gene-matched permutation test
# --------------------------------------------------
# The Fisher occupancy test above is a consistency check: the observed regions
# are built around variants selected because they are in ClinVar and COSMIC, so
# they are expected to contain such variants. This test removes every shared
# (defining) position from the target SNVs first, and compares the observed
# regions with control windows of the same width drawn from exons of the SAME
# gene(s). A small p means OTHER pathogenic variants cluster near these sites
# more than elsewhere in the same genes (a hotspot signal); it is not evidence
# that the variants cause cancer.

def lo_positions_by_chrom(positions):
    """positions: iterable of (chrom, start0). Returns sorted unique arrays per chromosome."""
    by_chrom = defaultdict(list)
    for chrom, start in positions:
        by_chrom[norm_chr(chrom)].append(int(start))
    return {c: np.unique(np.asarray(v, dtype=np.int64)) for c, v in by_chrom.items()}


def lo_read_gtf_exons(path, log=None):
    """Merged exon intervals per gene from a GENCODE GTF (.gtf or .gtf.gz)."""
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    gid_re = re.compile(r'gene_id "([^"]+)"')
    gname_re = re.compile(r'gene_name "([^"]+)"')
    tmp = defaultdict(lambda: [None, [], [], ""])
    n = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            m = gid_re.search(f[8])
            if not m:
                continue
            g = tmp[m.group(1)]
            g[0] = norm_chr(f[0])
            g[1].append(int(f[3]) - 1)  # GTF 1-based closed -> BED 0-based half-open
            g[2].append(int(f[4]))
            if not g[3]:
                mm = gname_re.search(f[8]); g[3] = mm.group(1) if mm else m.group(1)
            n += 1
            if log and n % 1000000 == 0:
                log(f"  ... {n:,} exons read")
    genes = {}
    for gid, (c, ss, ee, nm) in tmp.items():
        merged = []
        for s, e in sorted(zip(ss, ee)):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        a = np.asarray(merged, dtype=np.int64)
        genes[gid] = (c, a[:, 0], a[:, 1], nm)
    if log:
        log(f"  {n:,} exons in {len(genes):,} genes")
    if not genes:
        raise ValueError(f"No exon lines were found in {os.path.basename(str(path))}. "
                         "Select the complete GENCODE GTF (e.g. gencode.v49.annotation.gtf.gz).")
    return genes


def lo_hits(regions, targets):
    """Boolean array: does each (chrom, start, end) region contain >= 1 target position?"""
    out = np.zeros(len(regions), dtype=bool)
    for i, (c, s, e) in enumerate(regions):
        arr = targets.get(c)
        if arr is None or len(arr) == 0:
            continue
        j = np.searchsorted(arr, s, side="left")
        out[i] = j < len(arr) and arr[j] < e
    return out


def lo_near(c, s, e, positions, buffer):
    arr = positions.get(c)
    if arr is None or len(arr) == 0:
        return False
    j = np.searchsorted(arr, s - buffer, side="left")
    return j < len(arr) and arr[j] < e + buffer


def lo_genes_for_region(c, s, e, gene_index):
    found = []
    for gid, (gc, gs, ge, _) in gene_index.get(c, []):
        k = np.searchsorted(ge, s, side="right")
        if k < len(gs) and gs[k] < e:
            found.append(gid)
    return found


def lo_pool(gene_ids, genes):
    if not gene_ids:
        return None
    starts = np.concatenate([genes[g][1] for g in gene_ids])
    ends = np.concatenate([genes[g][2] for g in gene_ids])
    lens = ends - starts
    keep = lens >= 1
    starts, lens = starts[keep], lens[keep]
    if lens.sum() == 0:
        return None
    return starts, lens, np.cumsum(lens)


def lo_sample_control(rng, c, width, pools, avoid, buffer, tries=2000):
    """pools: [(pool, gene_matched_flag), ...], tried in order."""
    half = width // 2
    for pool, matched in pools:
        if pool is None:
            continue
        starts, lens, cum = pool
        for _ in range(tries):
            r = rng.integers(0, cum[-1])
            k = np.searchsorted(cum, r, side="right")
            pos = starts[k] + (r - (cum[k] - lens[k]))
            s, e = int(pos - half), int(pos - half + width)
            if not lo_near(c, s, e, avoid, buffer):
                return (c, s, e), matched
    return None, False


def leaveout_matched_test(region_sets, shared_positions, target_sets, gtf_path,
                          n_sets=1000, seed=42, buffer=100, log=print):
    """Leave-out, gene-matched permutation test.

    region_sets: [(label, [(chrom, start, end), ...]), ...]  observed regions
    shared_positions: [(chrom, start0), ...]  defining positions to remove
    target_sets: [(label, [(chrom, start0), ...]), ...]  target SNVs
    Returns one result dict per (region set, target set).
    """
    shared = lo_positions_by_chrom(shared_positions)
    log(f"Shared (defining) positions removed from targets: {sum(len(v) for v in shared.values()):,}")
    log(f"Reading GENCODE exons from {os.path.basename(str(gtf_path))} (this can take a few minutes) ...")
    genes = lo_read_gtf_exons(gtf_path, log)
    gene_index, chrom_genes = defaultdict(list), defaultdict(list)
    for gid, g in genes.items():
        gene_index[g[0]].append((gid, g)); chrom_genes[g[0]].append(gid)
    chrom_pool_cache = {}

    targets = []
    for label, positions in target_sets:
        t_all = lo_positions_by_chrom(positions)
        n_all = sum(len(v) for v in t_all.values())
        t = {}
        for c, arr in t_all.items():
            ex = shared.get(c)
            t[c] = arr[~np.isin(arr, ex)] if ex is not None else arr
        n_kept = sum(len(v) for v in t.values())
        targets.append((label, t, n_all, n_kept))
        log(f"  {label}: {n_all:,} unique positions; {n_kept:,} after removing shared positions")

    results = []
    for region_label, regions in region_sets:
        regions = [(norm_chr(c), int(s), int(e)) for c, s, e in regions]
        log(f"\n=== Observed regions: {region_label} ({len(regions)} regions)")
        region_genes = [lo_genes_for_region(c, s, e, gene_index) for c, s, e in regions]
        no_gene = sum(1 for g in region_genes if not g)
        if no_gene:
            log(f"  Note: {no_gene} regions overlap no exon; their controls use exons on the same chromosome.")

        avoid = defaultdict(list)
        for c, arr in shared.items():
            avoid[c].extend(arr.tolist())
        for c, s, e in regions:
            avoid[c].extend(range(s, e))
        avoid = {c: np.unique(np.asarray(v, dtype=np.int64)) for c, v in avoid.items()}

        pools = []
        for (c, s, e), gids in zip(regions, region_genes):
            if c not in chrom_pool_cache:
                chrom_pool_cache[c] = lo_pool(chrom_genes.get(c, []), genes)
            pools.append([(lo_pool(gids, genes), True), (chrom_pool_cache[c], False)])

        rng = np.random.default_rng(seed)
        controls, fallback = [], 0
        log(f"  Drawing {n_sets:,} sets of gene-matched control windows ...")
        for rep in range(n_sets):
            control_set = []
            for (c, s, e), pl in zip(regions, pools):
                window, matched = lo_sample_control(rng, c, e - s, pl, avoid, buffer)
                if window is None:
                    raise RuntimeError(f"Could not place a control window for {c}:{s}-{e}. Check that the GENCODE GTF "
                                       "uses the same chromosome names, or use a smaller buffer.")
                fallback += (not matched)
                control_set.append(window)
            controls.append(control_set)
            if (rep + 1) % 250 == 0:
                log(f"    {rep + 1:,} / {n_sets:,}")
        if fallback:
            log(f"  Note: {fallback:,} of {n_sets * len(regions):,} control windows used same-chromosome exons "
                "because the matched gene had no free exonic space.")

        for target_label, t, n_all, n_kept in targets:
            observed = int(lo_hits(regions, t).sum())
            ctrl = np.array([lo_hits(cs, t).sum() for cs in controls])
            p = (1 + int((ctrl >= observed).sum())) / (n_sets + 1)
            results.append({
                "Region_set": region_label, "Target": target_label, "Regions": len(regions),
                "Target_unique_positions": n_all, "Target_positions_after_leave_out": n_kept,
                "Observed_regions_hit": observed,
                "Observed_rate_percent": 100.0 * observed / len(regions) if regions else float("nan"),
                "Control_mean_hit": float(ctrl.mean()), "Control_SD_hit": float(ctrl.std(ddof=1)),
                "Control_min_hit": int(ctrl.min()), "Control_max_hit": int(ctrl.max()),
                "Empirical_one_sided_p": p, "Control_sets": n_sets, "Seed": seed, "Buffer_bp": buffer,
                "Control_windows_from_same_chromosome_fallback": fallback,
            })
            log(f"\n  Target: {target_label}")
            log(f"    Observed regions hit: {observed}/{len(regions)} ({100.0 * observed / len(regions):.2f}%)")
            log(f"    Gene-matched controls hit, mean (SD) over {n_sets:,} sets: "
                f"{ctrl.mean():.2f} ({ctrl.std(ddof=1):.2f}); min {ctrl.min()}, max {ctrl.max()}")
            log(f"    Empirical one-sided p (observed >= control): {p:.4g}")
    log("\nInterpretation: a small p means pathogenic variants other than the defining ones cluster near "
        "these sites more than elsewhere in the same genes (a hotspot signal). It is not evidence that the "
        "variants cause cancer, and it does not show that the RegulomeDB or RBP annotation causes the clustering.")
    return results


def _is_usable_gtf(candidate):
    """Accept only complete GTF files (.gtf or .gtf.gz), never partial downloads."""
    try:
        candidate = Path(candidate)
        name = candidate.name.lower()
        if not (name.endswith(".gtf") or name.endswith(".gtf.gz")):
            return False  # rejects e.g. gencode.v49.annotation.gtf.gz.part
        return candidate.is_file() and candidate.stat().st_size > 1_000_000
    except Exception:
        return False


def find_gencode_gtf(extra_folders=()):
    """Locate a complete local GENCODE GTF.

    Search order: the folders of the files already selected in the main window
    (and their parent/references folders), the saved 'gencode_gtf' path, then the
    folders searched by the ML prediction window. Partial downloads are ignored.
    """
    folders = []
    for folder in extra_folders:
        if not folder:
            continue
        folder = Path(folder)
        folders.extend([folder, folder / "references", folder.parent, folder.parent / "references"])
    home = Path.home()
    folders.extend([REFERENCES_DIR, DATA_DIR, APP_DIR, APP_DIR.parent / "references",
                    home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references",
                    home / "Desktop" / "genomic_annotation_project" / "references",
                    home / "Desktop" / "genomic-mutation-app" / "data", CACHE_DIR])
    try:
        configured = _load_config().get("gencode_gtf", "")
        if configured and _is_usable_gtf(configured):
            return str(Path(configured).resolve())
    except Exception:
        pass
    seen = set()
    for folder in folders:
        try:
            key = str(folder.resolve()).lower()
            if key in seen or not folder.is_dir():
                continue
            seen.add(key)
            preferred = [folder / n for n in ("gencode.v49.annotation.gtf.gz", "gencode.v49.annotation.gtf",
                                               "gencode.v48.annotation.gtf.gz", "gencode.v48.annotation.gtf")]
            for candidate in preferred + sorted(folder.glob("gencode*.gtf*")):
                if _is_usable_gtf(candidate):
                    return str(candidate.resolve())
        except Exception:
            continue
    return ""

# --------------------------------------------------
# Statistical analysis
# --------------------------------------------------


# --------------------------------------------------
# Tkinter application
# --------------------------------------------------

# --------------------------------------------------
# Automated data hub: ClinVar/COSMIC API, local cache, and bulk integration
# --------------------------------------------------
import gzip
import json
import hashlib
import time
import sqlite3
import threading
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

try:
    import requests
except ImportError:
    requests = None

CACHE_DIR = Path.home() / ".genomic_mutation_annotation_tool" / "cache"
CONFIG_PATH = CACHE_DIR.parent / "config.json"
CLINVAR_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
COSMIC_CLINICAL_TABLES = "https://clinicaltables.nlm.nih.gov/api/cosmic/v4/search"
CLINVAR_VCF_GRCH38 = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
GENCODE_GTF_GRCH38 = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz"

APP_DIR = Path(__file__).resolve().parent
REFERENCES_DIR = APP_DIR / "references"
DATA_DIR = APP_DIR / "data"

REFERENCE_FILENAMES = {
    "mutations": [
        "final_clean_intersection_coordinate_ML_legacy_six_column.bed",
        "final_clean_intersection.bed", "mutations.bed", "candidate_variants.bed"
    ],
    "reg": [
        "regulome_variants.bed", "46_RegulomeDB_Sites_extended_10bp.bed",
        "RegulomeDB.bed", "regulomeDB.bed"
    ],
    "rbp": [
        "240_Common_RBP_Sites.bed", "Common_RBP_Sites.bed", "common_rbp.bed"
    ],
    "tss": [
        "TSS_plus_minus_10kb_sorted.bed", "GENCODE_v49_TSS_plus_minus_10kb_GRCh38.bed",
        "tss.bed", "TSS.bed"
    ],
    "reg_controls": ["random_COSMIC_46_plus_minus_10bp.bed", "regulomedb_random_control.bed"],
    "rbp_controls": ["random_COSMIC_240_plus_minus_10bp.bed", "rbp_random_control.bed"],
    "lengths": ["hg38.chrom.sizes", "hg38.chromosome_lengths.tsv", "chromosome_lengths.tsv"],
    "clinvar_snvs": [
        "clinvar_snv.sorted.bed", "clinvar_pathogenic_snv.sorted.bed",
        "clinvar_pathogenic_snvs.bed", "clinvar_snvs.bed",
    ],
    "cosmic_snvs": [
        "cosmic_snv.sorted.bed", "cosmic_snvs.sorted.bed",
        "cosmic_snv.bed", "cosmic_snvs.bed", "cosmic_variants.bed",
    ],
}


def find_reference_for_key(key):
    """Find a configured reference in app-local references/ or data/ folders."""
    folders = [REFERENCES_DIR, DATA_DIR, APP_DIR]
    for folder in folders:
        for filename in REFERENCE_FILENAMES.get(key, []):
            candidate = folder / filename
            if candidate.is_file() and candidate.stat().st_size > 0:
                return str(candidate.resolve())
    # For common variants of filenames, only search within the designated folders.
    patterns = {
        "mutations": ["*intersection*.bed", "*candidate*variant*.bed"],
        "reg": ["*regulomedb*.bed", "*regulome*.bed"],
        "rbp": ["*common*rbp*.bed", "*rbp*sites*.bed"],
        "tss": ["*tss*.bed"],
        "reg_controls": ["*random*46*.bed", "*regulome*control*.bed"],
        "rbp_controls": ["*random*240*.bed", "*rbp*control*.bed"],
        "lengths": ["*chrom*.sizes", "*chromosome*length*.tsv"],
        "clinvar_snvs": ["*clinvar*snv*.bed", "*clinvar*pathogenic*.bed", "*clinvar*.vcf"],
        "cosmic_snvs": ["*cosmic*snv*.bed", "*cosmic*variant*.bed"],
    }
    for folder in folders[:2]:
        if folder.is_dir():
            for pattern in patterns.get(key, []):
                for candidate in sorted(folder.glob(pattern)):
                    if candidate.is_file() and candidate.stat().st_size > 0:
                        return str(candidate.resolve())
    return ""


def _cache_dirs():
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)


def _load_config():
    _cache_dirs()
    try:
        return json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _save_config(cfg):
    _cache_dirs()
    CONFIG_PATH.write_text(json.dumps(cfg, indent=2), encoding="utf-8")


def _get_json(url, params=None, timeout=30):
    """GET JSON with a 7-day local response cache to reduce repeated API calls."""
    if requests is None:
        raise RuntimeError("The 'requests' package is missing. Run: py -m pip install requests")
    _cache_dirs()
    cache_key = hashlib.sha256((url + "?" + urllib.parse.urlencode(params or {}, doseq=True)).encode("utf-8")).hexdigest()
    cache_file = CACHE_DIR / ("api_" + cache_key + ".json")
    if cache_file.exists() and (time.time() - cache_file.stat().st_mtime) < 7 * 86400:
        try:
            return json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            pass
    response = requests.get(url, params=params, timeout=timeout,
                            headers={"User-Agent": "GenomicMutationAnnotationTool/1.0 (academic research)"})
    response.raise_for_status()
    data = response.json()
    cache_file.write_text(json.dumps(data), encoding="utf-8")
    return data


def _download_to_cache(url, destination, timeout=60):
    if requests is None:
        raise RuntimeError("The 'requests' package is missing. Run: py -m pip install requests")
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = destination.with_suffix(destination.suffix + ".part")
    try:
        with requests.get(url, stream=True, timeout=timeout,
                          headers={"User-Agent": "GenomicMutationAnnotationTool/1.0 (academic research)"}) as response:
            response.raise_for_status()
            total = int(response.headers.get("content-length", 0))
            written = 0
            with open(tmp, "wb") as out:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        out.write(chunk)
                        written += len(chunk)
        tmp.replace(destination)
        return destination, written, total
    except Exception:
        try:
            if tmp.exists(): tmp.unlink()
        except OSError:
            pass
        raise


def _clinvar_search(gene="", chrom="", pos1="", ref="", alt="", retmax=20):
    """Query ClinVar E-utilities. Search is best-effort; raw API records are preserved."""
    gene = gene.strip()
    chrom = norm_chr(chrom).replace("chr", "") if chrom.strip() else ""
    pos1 = str(pos1).strip()
    if chrom and pos1.isdigit():
        # Prefer a coordinate query when coordinates are available.
        term = f'{chrom}[chr] AND {pos1}[chrpos38]'
    elif gene:
        term = f'{gene}[gene] AND human[orgn]'
    else:
        raise ValueError("Enter a gene symbol or chromosome plus 1-based position for ClinVar lookup.")
    search = _get_json(f"{CLINVAR_EUTILS}/esearch.fcgi", {
        "db": "clinvar", "term": term, "retmode": "json", "retmax": int(retmax)
    })
    ids = search.get("esearchresult", {}).get("idlist", [])
    if not ids:
        return {"query": term, "count": search.get("esearchresult", {}).get("count", "0"), "records": []}
    summary = _get_json(f"{CLINVAR_EUTILS}/esummary.fcgi", {
        "db": "clinvar", "id": ",".join(ids), "retmode": "json"
    })
    result = summary.get("result", {})
    records = []
    for uid in result.get("uids", ids):
        item = result.get(uid, {})
        records.append({
            "uid": uid,
            "title": item.get("title", ""),
            "accession": item.get("accession", ""),
            "clinical_significance": item.get("clinical_significance", {}),
            "variation_set": item.get("variation_set", []),
            "genes": item.get("genes", []),
            "raw_summary": item
        })
    return {"query": term, "count": search.get("esearchresult", {}).get("count", str(len(records))), "records": records}


def _cosmic_search(terms, max_list=50):
    """Use the public NLM Clinical Tables COSMIC API for limited lookups only."""
    terms = terms.strip()
    if not terms:
        raise ValueError("Enter a gene or mutation term for COSMIC lookup.")
    return _get_json(COSMIC_CLINICAL_TABLES, {
        "terms": terms, "maxList": min(max(int(max_list), 1), 500), "grchv": 38,
        "df": "MutationID,GeneName,MutationCDS,MutationAA,MutationGenomePosition,MutationDescription,PrimarySite,PrimaryHistology,GRChVer"
    })


def _parse_clinvar_vcf_to_sqlite(vcf_gz, db_path, log_cb=None):
    """Stream a GRCh38 ClinVar VCF into SQLite, avoiding loading the full VCF in RAM."""
    db_path = Path(db_path)
    if db_path.exists():
        db_path.unlink()
    conn = sqlite3.connect(str(db_path))
    conn.execute("CREATE TABLE variants (chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, id TEXT, info TEXT)")
    conn.execute("CREATE INDEX idx_variant ON variants(chrom,pos,ref,alt)")
    batch, count = [], 0
    with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            try:
                chrom, pos = norm_chr(parts[0]), int(parts[1])
            except ValueError:
                continue
            # Preserve multiallelic records as one row; split ALT to enable exact allele matching.
            for alt in parts[4].split(","):
                batch.append((chrom, pos, parts[3], alt, parts[2], parts[7]))
            if len(batch) >= 10000:
                conn.executemany("INSERT INTO variants VALUES (?,?,?,?,?,?)", batch)
                conn.commit()
                count += len(batch)
                batch.clear()
                if log_cb and count % 100000 == 0:
                    log_cb(f"Parsed approximately {count:,} ClinVar allele records…")
    if batch:
        conn.executemany("INSERT INTO variants VALUES (?,?,?,?,?,?)", batch)
        conn.commit()
        count += len(batch)
    conn.close()
    return count


def _intersect_cosmic_bed_with_clinvar(cosmic_path, sqlite_path, output_csv, log_cb=None):
    """Stream a BED-like COSMIC file and write coordinate/allele ClinVar matches.

    Input columns: chrom, start0, end0, optional REF, ALT, then any other fields.
    A file with a header is tolerated. Exact allele matching is used when REF/ALT
    are supplied; otherwise a coordinate-position match is reported as non-exact.
    """
    conn = sqlite3.connect(str(sqlite_path))
    out_path = Path(output_csv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    total = matched = exact = skipped = 0
    try:
        with open(cosmic_path, "r", encoding="utf-8-sig", errors="replace") as src, open(out_path, "w", newline="", encoding="utf-8") as out:
            writer = csv.writer(out)
            writer.writerow(["COSMIC_chrom", "COSMIC_start0", "COSMIC_end0", "COSMIC_ref", "COSMIC_alt", "COSMIC_extra", "ClinVar_match_type", "ClinVar_pos1", "ClinVar_ref", "ClinVar_alt", "ClinVar_ID", "ClinVar_INFO"])
            for line in src:
                line=line.strip()
                if not line or line.startswith(("#", "track", "browser")): continue
                fields = next(csv.reader([line])) if "," in line and "\t" not in line else line.split("\t") if "\t" in line else line.split()
                if len(fields)<3: skipped+=1; continue
                try:
                    chrom=norm_chr(fields[0]); start0=int(fields[1]); end0=int(fields[2])
                except (ValueError,IndexError):
                    skipped+=1; continue
                if start0<0 or end0<=start0:
                    skipped+=1; continue
                total+=1
                ref=fields[3] if len(fields)>4 else ""
                alt=fields[4] if len(fields)>4 else ""
                extra=" | ".join(fields[5:]) if len(fields)>5 else ""
                pos1=start0+1
                if ref and alt:
                    rows=conn.execute("SELECT pos,ref,alt,id,info FROM variants WHERE chrom=? AND pos=? AND ref=? AND alt=?", (chrom,pos1,ref,alt)).fetchall()
                    match_type="exact_allele"
                else:
                    rows=conn.execute("SELECT pos,ref,alt,id,info FROM variants WHERE chrom=? AND pos=? LIMIT 100", (chrom,pos1)).fetchall()
                    match_type="position_only" if rows else "no_match"
                if rows:
                    matched+=1
                    if match_type=="exact_allele": exact+=1
                    for r in rows:
                        writer.writerow([chrom,start0,end0,ref,alt,extra,match_type,*r])
                if log_cb and total%100000==0:
                    log_cb(f"Processed {total:,} COSMIC intervals; matched {matched:,} so far…")
        return {"cosmic_records":total,"matched_records":matched,"exact_allele_matches":exact,"skipped_records":skipped,"output":str(out_path)}
    finally:
        conn.close()


class AutomatedDataHub:
    """Toplevel data hub embedded in the existing Tkinter application."""
    def __init__(self, parent):
        self.parent = parent
        self.win = tk.Toplevel(parent)
        self.win.title("Automated Genomic Data Hub")
        self.win.geometry("1080x760")
        self.win.minsize(900, 650)
        _cache_dirs()
        self.config = _load_config()
        self._build_ui()

    def _build_ui(self):
        ttk.Label(self.win, text="Automated Genomic Data Hub", font=("Segoe UI", 17, "bold")).pack(anchor="w", padx=12, pady=(10, 2))
        ttk.Label(self.win, text="ClinVar API + limited COSMIC API search + local reference cache + bulk file integration. Unavailable sources are reported explicitly.", wraplength=1040).pack(anchor="w", padx=12, pady=(0, 8))
        tabs = ttk.Notebook(self.win)
        tabs.pack(fill="both", expand=True, padx=10, pady=8)

        # Single variant lookup tab
        single = ttk.Frame(tabs, padding=10)
        tabs.add(single, text="Single variant lookup")
        self.v = {k: tk.StringVar(value=val) for k, val in {
            "chrom":"chr1", "start":"", "end":"", "pos1":"", "ref":"", "alt":"", "gene":""
        }.items()}
        fields = [("chrom","Chromosome"),("start","Start (0-based)"),("end","End (exclusive)"),("pos1","Position (1-based)"),("ref","Reference allele"),("alt","Alternate allele"),("gene","Gene symbol (optional)")]
        for i, (key, label) in enumerate(fields):
            row, col = divmod(i, 2)
            ttk.Label(single, text=label).grid(row=row*2, column=col, sticky="w", padx=6, pady=(6,0))
            ttk.Entry(single, textvariable=self.v[key], width=38).grid(row=row*2+1, column=col, sticky="ew", padx=6, pady=(2,5))
        single.columnconfigure(0, weight=1); single.columnconfigure(1, weight=1)
        ttk.Button(single, text="Lookup ClinVar + COSMIC and annotate", command=self.lookup_variant).grid(row=8, column=0, columnspan=2, sticky="w", padx=6, pady=8)
        self.single_output = tk.Text(single, wrap="word", height=18)
        self.single_output.grid(row=9, column=0, columnspan=2, sticky="nsew", padx=6, pady=6)
        single.rowconfigure(9, weight=1)

        # Reference/cache tab
        refs = ttk.Frame(tabs, padding=10)
        tabs.add(refs, text="Reference data & cache")
        self.ref_vars = {}
        for i, (key, label) in enumerate([
            ("reg","RegulomeDB BED/TSV (local or URL)"),
            ("rbp","Common-RBP BED/TSV (local or URL)"),
            ("tss","TSS BED/TSV (local or URL)"),
            ("cosmic","Licensed COSMIC variant BED/TSV (local only)"),
            ("clinvar_vcf","ClinVar GRCh38 VCF.gz (download/cache path)"),
        ]):
            ttk.Label(refs, text=label).grid(row=i, column=0, sticky="w", padx=5, pady=5)
            var = tk.StringVar(value=self.config.get(key, ""))
            self.ref_vars[key] = var
            ttk.Entry(refs, textvariable=var).grid(row=i, column=1, sticky="ew", padx=5, pady=5)
            if key in {"cosmic", "clinvar_vcf"}:
                ttk.Button(refs, text="Browse", command=lambda k=key: self._browse_ref(k)).grid(row=i, column=2, padx=5)
            else:
                ttk.Button(refs, text="Browse", command=lambda k=key: self._browse_ref(k)).grid(row=i, column=2, padx=5)
        refs.columnconfigure(1, weight=1)
        ttk.Label(refs, text="Reference URLs are accepted for BED/TSV references. RegulomeDB and ENCODE data access/redistribution may be subject to provider terms; use an authorized direct-download URL. Downloads are cached locally.", wraplength=950).grid(row=5, column=0, columnspan=3, sticky="w", padx=5, pady=8)
        buttons = ttk.Frame(refs); buttons.grid(row=6, column=0, columnspan=3, sticky="w", padx=5, pady=6)
        ttk.Button(buttons, text="Save paths", command=self.save_refs).pack(side="left", padx=(0,6))
        ttk.Button(buttons, text="Download ClinVar GRCh38 VCF.gz", command=self.download_clinvar).pack(side="left", padx=(0,6))
        ttk.Button(buttons, text="Download GENCODE and build TSS ±10 kb BED", command=self.download_gencode_tss).pack(side="left")
        ttk.Label(refs, text=f"Cache folder: {CACHE_DIR}", wraplength=950).grid(row=7, column=0, columnspan=3, sticky="w", padx=5, pady=8)

        # Bulk integration tab
        bulk = ttk.Frame(tabs, padding=10)
        tabs.add(bulk, text="Bulk COSMIC–ClinVar")
        ttk.Label(bulk, text="Select your authorized COSMIC export in BED/TSV/CSV form with chromosome, start and end as the first three columns. For exact allele-level matching, include REF and ALT columns 4 and 5. ClinVar VCF is downloaded/cached separately.", wraplength=980).pack(anchor="w", pady=5)
        self.bulk_cosmic = tk.StringVar(value=self.config.get("cosmic", ""))
        line = ttk.Frame(bulk); line.pack(fill="x", pady=4)
        ttk.Entry(line, textvariable=self.bulk_cosmic).pack(side="left", fill="x", expand=True)
        ttk.Button(line, text="Browse COSMIC file", command=lambda: self._browse_bulk_cosmic()).pack(side="left", padx=6)
        ttk.Button(bulk, text="Build coordinate/allele SQLite index and intersect", command=self.run_bulk).pack(anchor="w", pady=6)
        self.bulk_output = tk.Text(bulk, wrap="word")
        self.bulk_output.pack(fill="both", expand=True, pady=5)

        # Log tab
        log = ttk.Frame(tabs, padding=10); tabs.add(log, text="Status / limitations")
        self.log_text = tk.Text(log, wrap="word"); self.log_text.pack(fill="both", expand=True)
        self.log_text.insert("end", "Cache and API status\n\nClinVar: NCBI E-utilities are used for single lookups. Large-scale data should use the official GRCh38 VCF download.\nCOSMIC: limited gene/term lookups use the NLM Clinical Tables endpoint. The endpoint does not support pagination; full exports require COSMIC login and the appropriate licence. The application will not bypass access controls or download licensed data without user authorization.\nRegulomeDB / RBP: no universal unrestricted download is assumed. Supply authorized local files or direct download URLs; the app caches URL downloads.\nML: overlap predictions are approximate; direct interval annotation is authoritative. This model predicts RBP and/or RegulomeDB overlap, not pathogenicity.\n")

    def _browse_ref(self, key):
        path = filedialog.askopenfilename(parent=self.win, title=f"Select {key} file", filetypes=[("Data files", "*.bed *.tsv *.txt *.csv *.gz"),("All files", "*.*")])
        if path:
            self.ref_vars[key].set(path)
            if key == "cosmic": self.bulk_cosmic.set(path)

    def _browse_bulk_cosmic(self):
        path = filedialog.askopenfilename(parent=self.win, title="Select authorized COSMIC export", filetypes=[("Data files", "*.bed *.tsv *.txt *.csv"),("All files", "*.*")])
        if path:
            self.bulk_cosmic.set(path); self.ref_vars["cosmic"].set(path)

    def save_refs(self):
        for k, var in self.ref_vars.items():
            self.config[k] = var.get().strip()
        self.config["cosmic"] = self.bulk_cosmic.get().strip() or self.config.get("cosmic", "")
        _save_config(self.config)
        # Propagate compatible paths to the original annotation window immediately.
        for key in ("reg", "rbp", "tss", "reg_controls", "rbp_controls"):
            try:
                if key in self.parent.paths and self.config.get(key) and os.path.exists(self.config[key]):
                    self.parent.paths[key].set(self.config[key])
            except Exception:
                pass
        messagebox.showinfo("Saved", f"Reference paths saved locally and applied to the main window where applicable.\n\n{CONFIG_PATH}", parent=self.win)

    def _resolve_reference(self, key):
        value = self.ref_vars[key].get().strip()
        if not value:
            return None
        if value.lower().startswith(("http://", "https://")):
            safe_name = key + "_reference.bed"
            target = CACHE_DIR / safe_name
            if not target.exists():
                _download_to_cache(value, target)
            self.config[key] = str(target)
            _save_config(self.config)
            self.ref_vars[key].set(str(target))
            try:
                if key in self.parent.paths:
                    self.parent.paths[key].set(str(target))
            except Exception:
                pass
            return str(target)
        return value if Path(value).exists() else None

    def _append(self, widget, text):
        widget.insert("end", text + "\n")
        widget.see("end")

    def lookup_variant(self):
        self.single_output.delete("1.0", "end")
        chrom = self.v["chrom"].get().strip()
        start = self.v["start"].get().strip()
        end = self.v["end"].get().strip()
        pos1 = self.v["pos1"].get().strip()
        gene = self.v["gene"].get().strip()
        ref, alt = self.v["ref"].get().strip(), self.v["alt"].get().strip()
        if start and not pos1:
            pos1 = str(int(start) + 1); self.v["pos1"].set(pos1)
        if pos1 and not start:
            start = str(int(pos1) - 1); self.v["start"].set(start)
        if start and not end:
            end = str(int(start) + max(1, len(ref) if ref else 1)); self.v["end"].set(end)
        if not gene and not (chrom and pos1):
            messagebox.showerror("Input required", "Enter a gene symbol or chromosome and position.", parent=self.win); return
        output = []
        output.append("SINGLE VARIANT LOOKUP — GRCh38 coordinates are assumed for coordinate searches.")
        output.append(f"Input: {chrom}:{start}-{end}; position1={pos1}; ref={ref or 'not supplied'}; alt={alt or 'not supplied'}; gene={gene or 'not supplied'}")
        output.append("\nCLINVAR API")
        try:
            result = _clinvar_search(gene=gene, chrom=chrom, pos1=pos1, ref=ref, alt=alt, retmax=20)
            output.append(f"Query: {result['query']} | search count reported by NCBI: {result['count']} | summaries returned: {len(result['records'])}")
            if not result["records"]:
                output.append("No ClinVar records returned for this query. This does not prove the variant is absent from ClinVar; coordinate syntax or variant normalization may differ.")
            for rec in result["records"][:20]:
                sig = rec.get("clinical_significance", {})
                output.append(f"- UID {rec['uid']} | {rec.get('accession','')} | {rec.get('title','')} | significance={sig}")
        except Exception as e:
            output.append(f"ClinVar unavailable: {e}")
        output.append("\nCOSMIC API (limited lookup only)")
        try:
            term = gene or f"{chrom}:{pos1}"
            cosmic = _cosmic_search(term, max_list=50)
            total = cosmic[0] if isinstance(cosmic, list) and cosmic else 0
            rows = cosmic[3] if isinstance(cosmic, list) and len(cosmic) > 3 else []
            output.append(f"Results reported by API: {total}; returned rows: {len(rows)}. This API does not support pagination.")
            for row in rows[:50]:
                output.append("- " + " | ".join(str(x) for x in row))
            if not rows:
                output.append("No COSMIC results returned. This limited search is not a substitute for a licensed full export.")
        except Exception as e:
            output.append(f"COSMIC API unavailable: {e}")
        output.append("\nLOCAL INTERVAL ANNOTATION")
        try:
            indices = {}
            for key in ("reg", "rbp", "tss"):
                path = self._resolve_reference(key)
                if path:
                    indices[key] = IntervalIndex(read_bed(path))
            if chrom and start and end:
                if int(start) < 0 or int(end) <= int(start):
                    raise ValueError("Invalid BED interval: require start >= 0 and end > start.")
                for key, label in [("tss","TSS overlap"),("reg","RegulomeDB overlap"),("rbp","RBP overlap")]:
                    if key in indices:
                        hit, details = overlap_details(indices[key], chrom, int(start), int(end))
                        output.append(f"{label}: {hit}; {details or 'no overlapping interval found'}")
                    else:
                        output.append(f"{label}: NOT ANNOTATED — no reference file/path configured.")
            else:
                output.append("Coordinate-based annotation requires chromosome, start, and end.")
        except Exception as e:
            output.append(f"Local annotation failed: {e}")
        output.append("\nML CLASSIFIER")
        try:
            # Use the already evaluated training CSV, if present beside the application.
            training_csv = Path(__file__).resolve().with_name("genomic_mutation_annotations.csv")
            if not training_csv.exists():
                output.append("ML not run: genomic_mutation_annotations.csv not found beside the app. Select it in the main ML prediction window.")
            elif not ML_AVAILABLE:
                output.append("ML not run: scikit-learn/pandas/numpy not installed.")
            else:
                d = pd.read_csv(training_csv, low_memory=False)
                booler = lambda s: s.astype(str).str.strip().str.upper().isin({"YES","Y","TRUE","1","OVERLAP","OVERLAPPED"})
                d["_target"] = (booler(d["RegulomeDB_overlap"]) | booler(d["Common_RBP_overlap"])).astype(int)
                numeric = [c for c in ["Start_0based","End_0based","Position_1based"] if c in d and pd.api.types.is_numeric_dtype(d[c]) and d[c].nunique(dropna=True)>1]
                categorical = [c for c in ["Gene","TSS_overlap"] if c in d and d[c].nunique(dropna=True)>1]
                feats = numeric + categorical
                transformers=[]
                if numeric: transformers.append(("num", Pipeline([("imputer",SimpleImputer(strategy="median",add_indicator=True)),("scaler",StandardScaler())]),numeric))
                if categorical: transformers.append(("cat", Pipeline([("imputer",SimpleImputer(strategy="most_frequent")),("onehot",OneHotEncoder(handle_unknown="ignore"))]),categorical))
                model=Pipeline([("prep",ColumnTransformer(transformers=transformers)),("model",LogisticRegression(max_iter=3000,class_weight="balanced",random_state=42))])
                model.fit(d[feats], d["_target"])
                sample={}
                for c in numeric:
                    raw={"Start_0based":start,"End_0based":end,"Position_1based":pos1}.get(c,"")
                    sample[c]=float(raw) if raw else np.nan
                tss_value = "UNKNOWN"
                if start and end and indices.get("tss"):
                    tss_value = "YES" if indices["tss"].find(chrom, int(start), int(end)) else "NO"
                for c in categorical:
                    sample[c]=gene if c=="Gene" else tss_value
                pred=int(model.predict(pd.DataFrame([sample],columns=feats))[0]); prob=float(model.predict_proba(pd.DataFrame([sample],columns=feats))[0,1])
                output.append(f"Predicted class: {pred} ({'any RBP/RegulomeDB overlap' if pred else 'neither overlap'}); estimated Class 1 probability={prob:.1%}.")
                output.append("Caution: this is a model estimate trained on the local annotated dataset, not a substitute for interval overlap; its features can memorize loci and probability is not calibrated.")
        except Exception as e:
            output.append(f"ML prediction unavailable: {e}")
        self.single_output.insert("end", "\n".join(output))

    def download_clinvar(self):
        target = Path(self.ref_vars["clinvar_vcf"].get().strip() or (CACHE_DIR / "clinvar_GRCh38.vcf.gz"))
        if target.exists() and target.stat().st_size > 1000000:
            if not messagebox.askyesno("Existing cache", f"A file already exists at:\n{target}\n\nDownload again and replace it?", parent=self.win):
                self.ref_vars["clinvar_vcf"].set(str(target)); return
        if not messagebox.askyesno("Large download", "The complete ClinVar GRCh38 VCF can be large and needs substantial disk space. Download it now? The file is streamed to disk and cached locally.", parent=self.win):
            return
        def work():
            try:
                p, size, total = _download_to_cache(CLINVAR_VCF_GRCH38, target, timeout=120)
                self.ref_vars["clinvar_vcf"].set(str(p)); self.config["clinvar_vcf"] = str(p); _save_config(self.config)
                self.win.after(0, lambda: messagebox.showinfo("ClinVar download complete", f"Saved: {p}\nBytes downloaded: {size:,}\nContent-Length: {total or 'not supplied'}", parent=self.win))
            except Exception as e:
                self.win.after(0, lambda: messagebox.showerror("Download failed", f"ClinVar download failed. No partial file was retained.\n\n{e}", parent=self.win))
        threading.Thread(target=work, daemon=True).start()

    def download_gencode_tss(self):
        target = CACHE_DIR / "gencode.v49.annotation.gtf.gz"
        bed_target = CACHE_DIR / "GENCODE_v49_TSS_plus_minus_10kb_GRCh38.bed"
        if not target.exists():
            if not messagebox.askyesno("Download GENCODE", "Download GENCODE v49 human annotation GTF (~large compressed file) and derive transcript TSS windows ±10 kb?", parent=self.win): return
            def download_worker():
                try:
                    _download_to_cache(GENCODE_GTF_GRCH38, target, timeout=120)
                    self.win.after(0, lambda: self._build_tss_bed(target, bed_target))
                except Exception as e:
                    self.win.after(0, lambda: messagebox.showerror("GENCODE download failed", str(e), parent=self.win))
            threading.Thread(target=download_worker, daemon=True).start()
        else:
            self._build_tss_bed(target, bed_target)

    def _build_tss_bed(self, gtf_path, bed_path):
        try:
            count = 0
            with gzip.open(gtf_path, "rt", encoding="utf-8", errors="replace") as src, open(bed_path, "w", encoding="utf-8") as out:
                for line in src:
                    if not line or line.startswith("#"): continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 9 or p[2] not in {"transcript", "gene"}: continue
                    try: start, end = int(p[3]), int(p[4])
                    except ValueError: continue
                    strand = p[6]
                    tss0 = start - 1 if strand == "+" else end - 1
                    left, right = max(0, tss0 - 10000), tss0 + 10001
                    attrs = p[8]
                    gene_name = ""
                    for bit in attrs.split(";"):
                        if "gene_name" in bit:
                            gene_name = bit.split('"')[1] if '"' in bit else ""
                            break
                    out.write(f"{norm_chr(p[0])}\t{left}\t{right}\t{gene_name}\tTSS_{strand}\n")
                    count += 1
            self.ref_vars["tss"].set(str(bed_path)); self.config["tss"] = str(bed_path); _save_config(self.config)
            messagebox.showinfo("TSS BED ready", f"Created {count:,} TSS windows ±10 kb from GENCODE v49.\n\n{bed_path}\n\nThese are transcript/gene TSS windows, not a substitute for a different reference definition used in your original analysis.", parent=self.win)
        except Exception as e:
            messagebox.showerror("TSS conversion failed", str(e), parent=self.win)

    def run_bulk(self):
        cosmic_path = self.bulk_cosmic.get().strip()
        vcf_path = self.ref_vars["clinvar_vcf"].get().strip()
        if not cosmic_path or not Path(cosmic_path).exists():
            messagebox.showerror("COSMIC file required", "Select a locally held COSMIC export that you are authorized to use. The app will not bypass COSMIC login/licensing.", parent=self.win); return
        if not vcf_path or not Path(vcf_path).exists():
            messagebox.showerror("ClinVar VCF required", "Download the official ClinVar GRCh38 VCF first using the Reference data tab.", parent=self.win); return
        if not messagebox.askyesno("Bulk analysis", "This builds a local SQLite index from the full ClinVar VCF and can take time and disk space. Continue?", parent=self.win): return
        self.bulk_output.delete("1.0", "end")
        def log(msg): self.win.after(0, lambda m=msg: self._append(self.bulk_output, m))
        def work():
            try:
                db_path = CACHE_DIR / "clinvar_GRCh38.sqlite"
                log(f"Streaming ClinVar VCF into SQLite: {vcf_path}")
                count = _parse_clinvar_vcf_to_sqlite(vcf_path, db_path, log_cb=log)
                log(f"ClinVar allele records indexed: {count:,}")
                log("Intersecting COSMIC records with ClinVar. Input must be GRCh38 and BED-like: chrom, start0, end0, optional REF and ALT in columns 4 and 5.")
                out_path = CACHE_DIR / "COSMIC_ClinVar_intersection.csv"
                stats = _intersect_cosmic_bed_with_clinvar(cosmic_path, db_path, out_path, log_cb=log)
                log(f"COSMIC records processed: {stats['cosmic_records']:,}")
                log(f"Records with ClinVar match: {stats['matched_records']:,}")
                log(f"Exact allele matches: {stats['exact_allele_matches']:,}")
                log(f"Skipped malformed/header records: {stats['skipped_records']:,}")
                log(f"Intersection CSV: {out_path}")
                annotated_path = CACHE_DIR / "COSMIC_ClinVar_intersection_annotated.csv"
                ref_paths = {}
                for key in ("reg", "rbp", "tss"):
                    raw_path = self.ref_vars[key].get().strip()
                    if raw_path and Path(raw_path).exists():
                        ref_paths[key] = raw_path
                if len(ref_paths) == 3:
                    log("Annotating matched variants against cached RegulomeDB, RBP and TSS intervals…")
                    reg_idx = IntervalIndex(read_bed(ref_paths["reg"]))
                    rbp_idx = IntervalIndex(read_bed(ref_paths["rbp"]))
                    tss_idx = IntervalIndex(read_bed(ref_paths["tss"]))
                    cats = defaultdict(int)
                    annotated_count = 0
                    with open(out_path, newline="", encoding="utf-8") as src, open(annotated_path, "w", newline="", encoding="utf-8") as dst:
                        reader = csv.DictReader(src)
                        writer = None
                        for i, row in enumerate(reader, 1):
                            mutation = {
                                "Chromosome": row["COSMIC_chrom"],
                                "Start_0based": int(row["COSMIC_start0"]),
                                "End_0based": int(row["COSMIC_end0"]),
                                "Position_1based": int(row["COSMIC_start0"]) + 1,
                                "Gene": row.get("COSMIC_extra", ""),
                                "Cancer_type": "",
                                "Count": "",
                                "Candidate_match": "YES",
                                "COSMIC_ref": row.get("COSMIC_ref", ""),
                                "COSMIC_alt": row.get("COSMIC_alt", ""),
                                "ClinVar_match_type": row.get("ClinVar_match_type", ""),
                                "ClinVar_ID": row.get("ClinVar_ID", ""),
                                "ClinVar_INFO": row.get("ClinVar_INFO", "")
                            }
                            result_row = annotate([mutation], reg_idx, rbp_idx, tss_idx)[0]
                            if writer is None:
                                writer = csv.DictWriter(dst, fieldnames=list(result_row.keys()))
                                writer.writeheader()
                            writer.writerow(result_row)
                            cats[result_row["Overlap_category"]] += 1
                            annotated_count += 1
                            if i % 100000 == 0: log(f"Annotated {i:,} matched rows…")
                    log(f"Annotated rows saved: {annotated_count:,} | {annotated_path}")
                    log("Overlap categories: " + "; ".join(f"{k}={v:,}" for k,v in cats.items()))
                else:
                    log("Automatic RBP/RegulomeDB/TSS annotation skipped: configure all three reference files in the Reference data tab.")
                log(f"ClinVar SQLite cache: {db_path}")
                details = (f"ClinVar allele records indexed: {count:,}\nCOSMIC records processed: {stats['cosmic_records']:,}\nRecords with ClinVar match: {stats['matched_records']:,}\nExact allele matches: {stats['exact_allele_matches']:,}\nSkipped records: {stats['skipped_records']:,}\n\nIntersection CSV:\n{out_path}")
                if len(ref_paths) == 3:
                    details += f"\n\nAnnotated CSV:\n{annotated_path}"
                details += "\n\nVerify genome build, alleles, and BED coordinate conventions before interpreting results."
                self.win.after(0, lambda d=details: messagebox.showinfo("Bulk analysis complete", d, parent=self.win))
            except Exception as e:
                log(f"ERROR: {e}")
                self.win.after(0, lambda: messagebox.showerror("Bulk processing failed", str(e), parent=self.win))
        threading.Thread(target=work, daemon=True).start()



def discover_dataset_files(folder):
    """Recursively identify genomic input files by filename.

    Random controls are handled separately from observed RegulomeDB/RBP files.
    In particular, supports the user's files:
      - random_COSMIC_46_plus_minus_10bp.bed  (RegulomeDB control)
      - random_COSMIC_240_plus_minus_10bp.bed (Common-RBP control)
    Ambiguous matches are returned as None so the user can select manually.
    """
    candidates = {
        "mutations": (("intersection", "mutation", "variant", "cosmic_clinvar"),
                      ("control", "random", "regulome", "rbp", "tss")),
        "reg": (("regulome",), ("control", "random")),
        "rbp": (("common_rbp", "rbp_sites", "rbp"), ("control", "random")),
        "tss": (("tss", "transcription_start"), ("control", "random")),
        # These are handled by dedicated positive matching rules below.
        "reg_controls": ((), ()),
        "rbp_controls": ((), ()),
        "lengths": (("chromosome_lengths", "chrom.sizes", "chrom_sizes", "hg38.chrom"),
                    ("control", "random")),
        "clinvar_snvs": (("clinvar",), ("control", "random", "intersection", "tss")),
        "cosmic_snvs": (("cosmic",), ("control", "random", "intersection", "clinvar")),
    }

    extensions = {".bed", ".tsv", ".txt", ".csv", ".sizes", ".vcf", ".gz"}
    all_files = []
    for root, dirs, files in os.walk(folder):
        dirs[:] = [d for d in dirs if d not in {".git", "__pycache__"}]
        for filename in files:
            path = os.path.join(root, filename)
            if os.path.splitext(filename.lower())[1] in extensions:
                all_files.append(path)

    found = {}
    for key, (include, exclude) in candidates.items():
        matches = []
        for path in all_files:
            name = os.path.basename(path).lower().replace("-", "_").replace(" ", "_")

            # Control files need their own positive matching rules. Do not apply
            # the observed-file exclusion rule to them.
            if key == "reg_controls":
                is_reg_control = (
                    (("regulome" in name) and ("control" in name or "random" in name))
                    or ("random" in name and "46" in name)
                )
                if is_reg_control and not any(x in name for x in ("rbp", "common_rbp", "clinvar")):
                    matches.append(path)
                continue

            if key == "rbp_controls":
                is_rbp_control = (
                    (("rbp" in name or "common_rbp" in name) and
                     ("control" in name or "random" in name))
                    or ("random" in name and "240" in name)
                )
                if is_rbp_control and not any(x in name for x in ("regulome", "clinvar")):
                    matches.append(path)
                continue

            if not any(token in name for token in include):
                continue
            if any(token in name for token in exclude):
                continue

            if key == "mutations" and "clinvar" in name and "cosmic" not in name:
                continue
            if key == "clinvar_snvs":
                if not any(x in name for x in ("snv", "pathogenic", "variant", ".vcf")):
                    continue
                if "intersection" in name or "tss" in name:
                    continue
            if key == "cosmic_snvs":
                if not any(x in name for x in ("snv", "variant")):
                    continue
                if "intersection" in name or "clinvar" in name:
                    continue
            matches.append(path)

        if not matches:
            continue

        def priority(path):
            name = os.path.basename(path).lower().replace("-", "_").replace(" ", "_")
            exact_names = {x.lower() for x in REFERENCE_FILENAMES.get(key, [])}
            score = 0 if name in exact_names else 100

            if key == "mutations":
                # Prefer the 397-record legacy six-column coordinate file used
                # for the main thesis analysis (215 records, 11 cancer types).
                # The 409-row allele-expanded ML_compatible file repeats a
                # coordinate once per allele combination and is not the main input.
                if "coordinate_ml_legacy_six_column" in name:
                    score -= 300
                elif "coordinate_ml_compatible" in name:
                    score += 200

            if key == "reg":
                extended = any(x in name for x in ("extended", "padded", "10bp", "10_bp", "plus_minus_10"))
                if extended:
                    score -= 150
                elif "regulome_variants" in name:
                    score += 100
            elif key == "rbp":
                common = "common" in name
                extended = any(x in name for x in ("extended", "padded", "10bp", "10_bp", "plus_minus_10"))
                # Strongly prefer the padded/extended Common-RBP BED over the
                # unextended 240_Common_RBP_Sites.bed, even if the latter is
                # listed as an exact legacy filename.
                if common and extended:
                    score -= 250
                elif extended:
                    score -= 100
                elif common:
                    score -= 30
            elif key == "reg_controls":
                if "46" in name:
                    score -= 100
                if "regulome" in name:
                    score -= 50
            elif key == "rbp_controls":
                if "240" in name:
                    score -= 100
                if "rbp" in name or "common" in name:
                    score -= 50
            return (score, len(name), path.lower())

        matches.sort(key=priority)
        best = matches[0]
        best_name = os.path.basename(best).lower()

        # Prefer the purpose-built extended observed files and the specifically
        # numbered random-control files. Otherwise require an unambiguous match.
        preferred = (
            key == "mutations" and "coordinate_ml_legacy_six_column" in best_name
        ) or (
            key == "reg" and any(x in best_name for x in ("extended", "padded", "10bp", "10_bp", "plus_minus_10"))
        ) or (
            key == "rbp" and "common" in best_name and any(x in best_name for x in ("extended", "padded", "10bp", "10_bp", "plus_minus_10"))
        ) or (
            key == "reg_controls" and "46" in best_name
        ) or (
            key == "rbp_controls" and "240" in best_name
        )

        exact = best_name in {x.lower() for x in REFERENCE_FILENAMES.get(key, [])}
        found[key] = best if len(matches) == 1 or exact or preferred else None

    return found


class MutationApp(tk.Tk):

    def __init__(self):
        super().__init__()

        self.title(APP_TITLE)
        self.geometry("1450x800")
        self.minsize(1000, 600)

        self.paths = {"clinvar_snvs": tk.StringVar(), "cosmic_snvs": tk.StringVar()}
        self.dataset_folder = tk.StringVar()
        self.results = []
        self.clinvar_statistics = []
        self.cosmic_statistics = []
        self.highlight_interval = None
        # Persist the last manually entered BED interval so the ML window can
        # always retrieve it, even after annotation or a GUI refresh.
        self.last_manual_coordinate = None
        self._ml_coordinate_vars = None
        self.leaveout_results = []
        self._leaveout_running = False

        self.build_ui()
        # Reuse locally saved paths so users do not need to browse every launch.
        try:
            saved = _load_config()
            saved_folder = saved.get("dataset_folder", "")
            if saved_folder and os.path.isdir(saved_folder):
                self.dataset_folder.set(saved_folder)
                self.auto_detect_dataset_files(saved_folder, show_message=False)
            key_map = {"mutations": "mutations", "reg": "reg", "rbp": "rbp", "tss": "tss",
                       "reg_controls": "reg_controls", "rbp_controls": "rbp_controls",
                       "clinvar_snvs": "clinvar_snvs", "cosmic_snvs": "cosmic_snvs"}
            for key, config_key in key_map.items():
                path = saved.get(config_key, "")
                if path and os.path.exists(path) and key in self.paths:
                    self.paths[key].set(path)
            # Re-scan after restoring saved paths so the selected dataset folder
            # takes precedence over stale paths from an earlier run (especially
            # the old unextended Common-RBP BED).
            if saved_folder and os.path.isdir(saved_folder):
                self.auto_detect_dataset_files(saved_folder, show_message=False)
        except Exception:
            pass

        # Portable fallback: automatically load matching files from ./references/
        # if saved absolute paths belong to another computer.
        try:
            skip_reference_fallback = bool(_load_config().get("files_cleared", False))
        except Exception:
            skip_reference_fallback = False
        for key, variable in self.paths.items():
            current = variable.get().strip()
            if not skip_reference_fallback and (not current or not os.path.isfile(current)):
                discovered = find_reference_for_key(key)
                if discovered:
                    variable.set(discovered)
                    try:
                        saved = _load_config()
                        saved[key] = discovered
                        _save_config(saved)
                    except Exception:
                        pass

    def build_ui(self):
        # Main page: vertical scrolling only. Keep its width locked to the
        # visible window so horizontal movement cannot expand the whole UI.
        # The results Treeview retains its own independent horizontal scrollbar.
        scroll_host = ttk.Frame(self)
        scroll_host.pack(fill="both", expand=True)

        main_canvas = tk.Canvas(scroll_host, highlightthickness=0)
        main_yscroll = ttk.Scrollbar(
            scroll_host, orient="vertical", command=main_canvas.yview
        )
        main_canvas.configure(yscrollcommand=main_yscroll.set)

        main_yscroll.pack(side="right", fill="y")
        main_canvas.pack(side="left", fill="both", expand=True)

        main_content = ttk.Frame(main_canvas)
        main_window = main_canvas.create_window(
            (0, 0), window=main_content, anchor="nw"
        )

        def _update_main_scrollregion(_event=None):
            main_canvas.configure(scrollregion=main_canvas.bbox("all"))

        def _fit_main_content_width(event):
            main_canvas.itemconfigure(main_window, width=event.width)

        main_content.bind("<Configure>", _update_main_scrollregion)
        main_canvas.bind("<Configure>", _fit_main_content_width)

        ttk.Label(
            main_content,
            text=APP_TITLE,
            font=("Segoe UI", 18, "bold")
        ).pack(anchor="w", padx=12, pady=8)

        files = ttk.LabelFrame(main_content, text="Input files")
        files.pack(fill="x", padx=12, pady=4)

        folder_row = ttk.Frame(files)
        folder_row.grid(row=0, column=0, columnspan=3, sticky="ew", padx=5, pady=4)
        ttk.Button(folder_row, text="Select dataset folder & auto-detect",
                   command=self.choose_dataset_folder).pack(side="left")
        ttk.Button(folder_row, text="Clear files",
                   command=self.clear_files).pack(side="left", padx=(6, 0))
        ttk.Label(folder_row, textvariable=self.dataset_folder).pack(side="left", padx=8)

        fields = [
            ("mutations", "Mutation BED/TSV"),
            ("reg", "RegulomeDB BED"),
            ("rbp", "Common-RBP BED"),
            ("tss", "TSS BED"),
            ("reg_controls", "RegulomeDB random control BED"),
            ("rbp_controls", "Common-RBP random control BED"),
        ]

        for i, (key, label) in enumerate(fields):
            ttk.Label(files, text=label, width=28).grid(
                row=i + 1, column=0, sticky="w", padx=5, pady=2
            )

            var = tk.StringVar()
            self.paths[key] = var

            ttk.Entry(files, textvariable=var).grid(
                row=i + 1, column=1, sticky="ew", padx=5, pady=2
            )

            ttk.Button(
                files,
                text="Browse",
                command=lambda k=key: self.browse(k)
            ).grid(row=i + 1, column=2, padx=5, pady=2)

        # Required SNV datasets for the independent ClinVar/COSMIC Fisher validation tests.
        ttk.Label(files, text="ClinVar pathogenic SNVs", width=28).grid(
            row=len(fields) + 1, column=0, sticky="w", padx=5, pady=2)
        ttk.Entry(files, textvariable=self.paths["clinvar_snvs"]).grid(
            row=len(fields) + 1, column=1, sticky="ew", padx=5, pady=2)
        ttk.Button(files, text="Upload / Browse", command=self.browse_clinvar).grid(
            row=len(fields) + 1, column=2, padx=5, pady=2)

        ttk.Label(files, text="COSMIC SNVs", width=28).grid(
            row=len(fields) + 2, column=0, sticky="w", padx=5, pady=2)
        ttk.Entry(files, textvariable=self.paths["cosmic_snvs"]).grid(
            row=len(fields) + 2, column=1, sticky="ew", padx=5, pady=2)
        ttk.Button(files, text="Upload / Browse", command=self.browse_cosmic).grid(
            row=len(fields) + 2, column=2, padx=5, pady=2)

        files.columnconfigure(1, weight=1)

        actions = ttk.Frame(main_content)
        actions.pack(fill="x", padx=12, pady=5)

        buttons = [
            ("Load and annotate", self.load_and_annotate),
            ("Run statistical tests", self.run_statistics),
            ("Export Fisher results CSV", self.export_fisher_results),
            ("ML Region Prediction", self.open_ml_predictor),
            ("Leave-out matched test", self.run_leaveout_test),
            ("Export leave-out CSV", self.export_leaveout_results),
            ("Export annotated CSV", self.export_results),
        ]

        for label, command in buttons:
            ttk.Button(
                actions, text=label, command=command
            ).pack(side="left", padx=(0, 6))

        manual = ttk.LabelFrame(
            main_content, text="Manual coordinate entry (BED convention)"
        )
        manual.pack(fill="x", padx=12, pady=4)

        self.manual_vars = {}

        # Manual lookup intentionally asks for coordinates only.
        # Gene, cancer type, and count are retrieved from the master variant file.
        manual_fields = [
            ("chrom", "Chromosome", "chr1"),
            ("start", "Start (0-based)", ""),
            ("end", "End (exclusive)", "")
        ]

        for col, (key, label, default) in enumerate(manual_fields):
            ttk.Label(manual, text=label).grid(
                row=0, column=col, padx=4, sticky="w"
            )

            var = tk.StringVar(value=default)
            self.manual_vars[key] = var

            ttk.Entry(manual, textvariable=var, width=18).grid(
                row=1, column=col, padx=4, pady=4
            )

        ttk.Button(
            manual, text="Add coordinate",
            command=self.add_manual
        ).grid(row=1, column=3, padx=6)

        ttk.Button(
            manual, text="Clear manual",
            command=self.clear_manual
        ).grid(row=1, column=4, padx=6)


        self.status = tk.StringVar(
            value="Select reference files and a mutation file, "
                  "or enter coordinates manually."
        )

        ttk.Label(
            main_content, textvariable=self.status, wraplength=1350
        ).pack(fill="x", padx=12, pady=4)

        self.tabs = ttk.Notebook(main_content)
        self.tabs.pack(fill="both", expand=True, padx=12, pady=5)

        frame = ttk.Frame(self.tabs)
        self.tabs.add(frame, text="Annotated variants")

        self.tree = ttk.Treeview(frame, show="headings")
        ys = ttk.Scrollbar(frame, orient="vertical",
                           command=self.tree.yview)
        xs = ttk.Scrollbar(frame, orient="horizontal",
                           command=self.tree.xview)

        self.tree.configure(
            yscrollcommand=ys.set,
            xscrollcommand=xs.set
        )

        self.tree.grid(row=0, column=0, sticky="nsew")
        # Copy support: Ctrl+C / right-click row / right-click column heading.
        self.tree.bind("<Control-c>", self.copy_selected_rows)
        self.tree.bind("<Control-C>", self.copy_selected_rows)
        self.tree.bind("<Button-3>", self.show_tree_copy_menu)
        self.tree.bind("<Button-2>", self.show_tree_copy_menu)
        self.tree.bind("<Button-1>", self.remember_tree_header_click, add="+")
        self._tree_header_column = None
        self.tree_copy_menu = tk.Menu(self, tearoff=0)
        self.tree_copy_menu.add_command(label="Copy selected row(s)", command=self.copy_selected_rows)
        self.tree_copy_menu.add_command(label="Copy clicked row", command=self.copy_clicked_row)
        self.tree_copy_menu.add_command(label="Copy clicked column", command=self.copy_clicked_column)
        self.tree_copy_menu.add_separator()
        self.tree_copy_menu.add_command(label="Copy entire table", command=self.copy_entire_table)
        ys.grid(row=0, column=1, sticky="ns")
        xs.grid(row=1, column=0, sticky="ew")

        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)

        stat_frame = ttk.Frame(self.tabs)
        self.tabs.add(stat_frame, text="Statistical results")

        # Keep all Fisher reports accessible with an independent scrollbar.
        stat_container = ttk.Frame(stat_frame)
        stat_container.pack(fill="both", expand=True)
        self.stat_text = tk.Text(stat_container, wrap="word")
        stat_y_scroll = ttk.Scrollbar(
            stat_container, orient="vertical", command=self.stat_text.yview
        )
        self.stat_text.configure(yscrollcommand=stat_y_scroll.set)
        self.stat_text.pack(side="left", fill="both", expand=True)
        stat_y_scroll.pack(side="right", fill="y")

        self.manual_records = []

        main_content.columnconfigure(0, weight=1)

    def remember_tree_header_click(self, event):
        region = self.tree.identify_region(event.x, event.y)
        if region == "heading":
            col = self.tree.identify_column(event.x)
            self._tree_header_column = col

    def show_tree_copy_menu(self, event):
        region = self.tree.identify_region(event.x, event.y)
        row_id = self.tree.identify_row(event.y)
        col_id = self.tree.identify_column(event.x)
        if row_id:
            if row_id not in self.tree.selection():
                self.tree.selection_set(row_id)
            self._tree_context_row = row_id
        else:
            self._tree_context_row = None
        if region == "heading":
            self._tree_header_column = col_id
        try:
            self.tree_copy_menu.tk_popup(event.x_root, event.y_root)
        finally:
            self.tree_copy_menu.grab_release()

    def _copy_to_clipboard(self, text):
        self.clipboard_clear()
        self.clipboard_append(text)
        self.update_idletasks()
        self.status.set("Copied table data to clipboard (tab-separated). Paste into Excel.")

    def copy_selected_rows(self, event=None):
        columns = list(self.tree["columns"])
        if not columns:
            return "break"
        selected = self.tree.selection()
        if not selected:
            return "break"
        lines = ["\t".join(str(self.tree.heading(c, "text")) for c in columns)]
        for item in selected:
            vals = self.tree.item(item, "values")
            lines.append("\t".join(str(v) for v in vals))
        self._copy_to_clipboard("\n".join(lines))
        return "break"

    def copy_clicked_row(self):
        item = getattr(self, "_tree_context_row", None)
        if not item:
            return
        columns = list(self.tree["columns"])
        headers = [str(self.tree.heading(c, "text")) for c in columns]
        values = [str(v) for v in self.tree.item(item, "values")]
        self._copy_to_clipboard("\t".join(headers) + "\n" + "\t".join(values))

    def copy_clicked_column(self):
        col_id = getattr(self, "_tree_header_column", None)
        if not col_id:
            return
        try:
            index = int(col_id.replace("#", "")) - 1
            columns = list(self.tree["columns"])
            if index < 0 or index >= len(columns):
                return
            column = columns[index]
            values = [str(self.tree.heading(column, "text"))]
            values.extend(str(self.tree.set(item, column)) for item in self.tree.get_children(""))
            self._copy_to_clipboard("\n".join(values))
        except (ValueError, tk.TclError):
            return

    def copy_entire_table(self):
        columns = list(self.tree["columns"])
        if not columns:
            return
        lines = ["\t".join(str(self.tree.heading(c, "text")) for c in columns)]
        for item in self.tree.get_children(""):
            lines.append("\t".join(str(v) for v in self.tree.item(item, "values")))
        self._copy_to_clipboard("\n".join(lines))

    def clear_files(self):
        """Clear selected input paths and in-memory results; never delete source files."""
        if not messagebox.askyesno(
            "Clear selected files",
            "Clear all selected dataset paths and loaded results?\n\n"
            "This will NOT delete any files from your computer.",
            parent=self
        ):
            return

        keys = (
            "mutations", "reg", "rbp", "tss", "reg_controls", "rbp_controls",
            "clinvar_snvs", "cosmic_snvs"
        )
        for key in keys:
            variable = self.paths.get(key)
            if variable is not None:
                variable.set("")

        self.dataset_folder.set("")
        self.results = []
        self.manual_records.clear()
        self.clinvar_statistics = []
        self.cosmic_statistics = []
        self.highlight_interval = None
        self.last_manual_coordinate = None

        # Drop cached interval indexes so no previous dataset can be reused.
        for attr in ("reg_index", "rbp_index", "tss_index"):
            if hasattr(self, attr):
                delattr(self, attr)

        if hasattr(self, "tree"):
            self.tree.delete(*self.tree.get_children())
            self.tree["columns"] = ()
        if hasattr(self, "stat_text"):
            self.stat_text.delete("1.0", "end")
        if hasattr(self, "manual_vars"):
            self.manual_vars["chrom"].set("chr1")
            self.manual_vars["start"].set("")
            self.manual_vars["end"].set("")
        self._sync_active_ml_coordinates()

        # Clear persisted paths as well, preventing old selections from returning.
        try:
            config = _load_config()
            config["dataset_folder"] = ""
            config["files_cleared"] = True
            for key in keys:
                config[key] = ""
            _save_config(config)
        except Exception as exc:
            messagebox.showwarning(
                "Configuration warning",
                f"The screen was cleared, but saved paths could not be reset:\n{exc}",
                parent=self
            )

        self.status.set("Selected files and loaded results cleared. Original files on disk were not deleted.")

    def choose_dataset_folder(self):
        folder = filedialog.askdirectory(title="Select folder containing genomic input files")
        if folder:
            self.dataset_folder.set(folder)
            self.auto_detect_dataset_files(folder, show_message=True)

    def auto_detect_dataset_files(self, folder, show_message=True):
        detected = discover_dataset_files(folder)
        config = _load_config()
        config["dataset_folder"] = folder
        config["files_cleared"] = False
        labels = {
            "mutations": "Mutation BED/TSV", "reg": "RegulomeDB BED",
            "rbp": "Common-RBP BED", "tss": "TSS BED",
            "reg_controls": "RegulomeDB control", "rbp_controls": "Common-RBP control",
            "clinvar_snvs": "ClinVar SNVs", "cosmic_snvs": "COSMIC SNVs"
        }
        loaded, ambiguous = [], []
        for key, path in detected.items():
            if key in self.paths and path:
                self.paths[key].set(path)
                config[key] = path
                loaded.append(f"{labels.get(key,key)}: {os.path.basename(path)}")
            elif key in detected and path is None:
                ambiguous.append(labels.get(key,key))
        _save_config(config)
        if loaded:
            self.status.set("Auto-detected: " + ", ".join(x.split(": ")[0] for x in loaded))
        if show_message:
            message = "Detected files:\n" + ("\n".join(loaded) if loaded else "No unambiguous matching files found.")
            if ambiguous:
                message += "\n\nMultiple possible matches (please Browse manually):\n" + "\n".join(ambiguous)
            messagebox.showinfo("Dataset folder scan", message, parent=self)

    def browse(self, key):
        path = filedialog.askopenfilename(
            title="Select input file",
            filetypes=[
                ("BED/TSV/Text", "*.bed *.tsv *.txt *.csv"),
                ("All files", "*.*")
            ]
        )

        if path:
            self.paths[key].set(path)
            try:
                config = _load_config()
                config[key] = path
                config["files_cleared"] = False
                _save_config(config)
            except Exception:
                pass

    def browse_clinvar(self):
        path = filedialog.askopenfilename(
            title="Select ClinVar pathogenic SNV dataset",
            filetypes=[("ClinVar / variant files", "*.vcf *.vcf.gz *.bed *.tsv *.txt *.csv"),
                      ("All files", "*.*")])
        if path:
            self.paths["clinvar_snvs"].set(path)
            config = _load_config()
            config["clinvar_snvs"] = path
            config["files_cleared"] = False
            _save_config(config)
            self.status.set(f"ClinVar pathogenic SNV dataset selected: {os.path.basename(path)}")

    def browse_cosmic(self):
        path = filedialog.askopenfilename(
            title="Select COSMIC SNV dataset",
            filetypes=[("BED/TSV/Text/CSV", "*.bed *.tsv *.txt *.csv"),
                      ("All files", "*.*")])
        if path:
            self.paths["cosmic_snvs"].set(path)
            config = _load_config()
            config["cosmic_snvs"] = path
            config["files_cleared"] = False
            _save_config(config)
            self.status.set(f"COSMIC SNV dataset selected: {os.path.basename(path)}")

    def _sync_active_ml_coordinates(self):
        """Copy the main-window BED coordinates into the open ML prediction form."""
        variables = getattr(self, "_ml_coordinate_vars", None)
        if not variables:
            return
        try:
            chrom = self.manual_vars["chrom"].get().strip() or "chr1"
            start = self.manual_vars["start"].get().strip()
            end = self.manual_vars["end"].get().strip()
            if not start and not end:
                saved = self.last_manual_coordinate or self.highlight_interval
                if saved:
                    chrom, saved_start, saved_end = saved
                    start, end = str(saved_start), str(saved_end)
            variables["Chromosome"].set(chrom)
            variables["Start_0based"].set(start)
            variables["End_0based"].set(end)
        except (KeyError, tk.TclError, RuntimeError):
            # The ML window may have been closed while the main window changed.
            self._ml_coordinate_vars = None

    def add_manual(self):
        """Look up manually entered coordinates in the selected master variant file."""
        try:
            raw_chrom = self.manual_vars["chrom"].get().strip()
            if not raw_chrom:
                raise ValueError
            chrom = norm_chr(raw_chrom)
            start = int(self.manual_vars["start"].get())
            end = int(self.manual_vars["end"].get())

            if not chrom or start < 0 or end <= start:
                raise ValueError

        except ValueError:
            messagebox.showerror(
                "Invalid coordinates",
                "Enter a chromosome, non-negative 0-based start, "
                "and end-exclusive coordinate greater than start."
            )
            return

        master_path = self.paths["mutations"].get().strip()
        if not master_path:
            messagebox.showwarning(
                "Master variant file required",
                "Select your 397-variant BED/TSV file in the Mutation BED/TSV field first."
            )
            return

        try:
            master_variants = load_mutations(master_path)
        except Exception as e:
            messagebox.showerror("Lookup error", f"Could not read the master variant file:\n{e}")
            return

        # Exact BED interval match: chromosome + 0-based start + end-exclusive.
        matches = [
            m for m in master_variants
            if m["Chromosome"] == chrom
            and m["Start_0based"] == start
            and m["End_0based"] == end
        ]

        # Avoid adding the same manually entered interval more than once when
        # the user clicks Add coordinate repeatedly.
        already_added = any(
            str(record.get("Chromosome", "")).strip().lower() == chrom.lower()
            and str(record.get("Start_0based", "")) == str(start)
            and str(record.get("End_0based", "")) == str(end)
            and str(record.get("Manual_lookup", "NO")).strip().upper() == "YES"
            for record in self.manual_records
        )

        if not already_added:
            if matches:
                for match in matches:
                    record = dict(match)
                    record["Candidate_match"] = "YES"
                    record["Manual_lookup"] = "YES"
                    self.manual_records.append(record)
                self.status.set(
                    f"Coordinate matched {len(matches)} record(s) in the candidate list. "
                    f"Gene/cancer/count retrieved automatically. Manual lookup records: {len(self.manual_records)}"
                )
            else:
                self.manual_records.append({
                    "Chromosome": chrom,
                    "Start_0based": start,
                    "End_0based": end,
                    "Position_1based": start + 1,
                    "Gene": "",
                    "Cancer_type": "",
                    "Count": "",
                    "Candidate_match": "NO",
                    "Manual_lookup": "YES"
                })
                self.status.set(
                    "Coordinate was not found as an exact interval in the candidate list. "
                    "It will still be annotated; gene/cancer/count may be resolved from local references."
                )
        else:
            self.status.set("This coordinate was already added; no duplicate record was created.")

        # Keep the coordinate visible in the main window and persist it for the ML form.
        self.highlight_interval = (chrom, start, end)
        self.last_manual_coordinate = (chrom, start, end)
        self._sync_active_ml_coordinates()

        # Automatically annotate the entered interval and refresh the result table.
        self.load_and_annotate()
        self._sync_active_ml_coordinates()
        self.status.set(
            f"{self.status.get()} | Selected ML coordinate: "
            f"{chrom}:{start}-{end} (0-based, end-exclusive)"
        )

    def clear_manual(self):
        self.manual_records.clear()
        self.highlight_interval = None
        self.last_manual_coordinate = None
        self.manual_vars["start"].set("")
        self.manual_vars["end"].set("")
        self._sync_active_ml_coordinates()
        self.status.set("Manual coordinate entries and ML coordinate selection cleared.")
        if self.results:
            self.show_results()

    def load_and_annotate(self):
        try:
            for key in ("reg", "rbp", "tss"):
                if not self.paths[key].get():
                    raise ValueError(f"Select the {key} reference file.")

            self.reg_index = IntervalIndex(
                read_bed(self.paths["reg"].get())
            )
            self.rbp_index = IntervalIndex(
                read_bed(self.paths["rbp"].get())
            )
            self.tss_index = IntervalIndex(
                read_bed(self.paths["tss"].get())
            )

            mutations = []

            if self.paths["mutations"].get():
                mutations.extend(
                    load_mutations(self.paths["mutations"].get())
                )

            mutations.extend(self.manual_records)

            if not mutations:
                raise ValueError(
                    "Choose a mutation file or enter coordinates manually."
                )

            # Remove true duplicate records while preserving distinct counts.
            # If either duplicate was manually looked up, preserve that flag.
            unique = []
            seen = {}
            for m in mutations:
                key = (
                    m["Chromosome"], m["Start_0based"], m["End_0based"],
                    m.get("Gene", ""), m.get("Cancer_type", ""),
                    m.get("Count", "")
                )
                if key not in seen:
                    seen[key] = len(unique)
                    unique.append(dict(m))
                else:
                    idx = seen[key]
                    if m.get("Manual_lookup") == "YES":
                        unique[idx]["Manual_lookup"] = "YES"
                    if m.get("Candidate_match") == "YES":
                        unique[idx]["Candidate_match"] = "YES"

            self.results = annotate(
                unique, self.reg_index, self.rbp_index, self.tss_index
            )

            self.show_results()

            both = sum(
                r["Overlap_category"] == "Both regulatory + RBP"
                for r in self.results
            )
            reg_only = sum(
                r["Overlap_category"] == "Regulatory only"
                for r in self.results
            )
            rbp_only = sum(
                r["Overlap_category"] == "RBP only"
                for r in self.results
            )
            neither = sum(
                r["Overlap_category"] == "Neither"
                for r in self.results
            )

            self.status.set(
                f"Annotated {len(self.results)} records | "
                f"Both: {both} | Regulatory only: {reg_only} | "
                f"RBP only: {rbp_only} | Neither: {neither}"
            )

        except Exception as e:
            messagebox.showerror("Annotation error", str(e))

    def show_results(self):
        if not self.results:
            return

        columns = list(self.results[0].keys())

        self.tree.delete(*self.tree.get_children())
        self.tree["columns"] = columns

        for col in columns:
            self.tree.heading(col, text=col)
            self.tree.column(
                col, width=min(max(len(col) * 8, 100), 280),
                stretch=True
            )

        self.tree.tag_configure(
            "coordinate_match",
            background="#FFF2CC",
            foreground="#202020"
        )
        highlighted_item = None
        target = self.highlight_interval

        for row in self.results:
            coords = (
                norm_chr(str(row.get("Chromosome", ""))),
                row.get("Start_0based"),
                row.get("End_0based")
            )
            is_match = False
            if target is not None:
                try:
                    is_match = (
                        coords[0] == norm_chr(target[0])
                        and int(float(coords[1])) == int(target[1])
                        and int(float(coords[2])) == int(target[2])
                    )
                except (TypeError, ValueError):
                    is_match = False

            item = self.tree.insert(
                "", "end",
                values=[row.get(c, "") for c in columns],
                tags=("coordinate_match",) if is_match else ()
            )
            if is_match:
                highlighted_item = item

        if highlighted_item:
            self.tree.see(highlighted_item)

    def run_statistics(self):
        if not self.results:
            messagebox.showwarning(
                "No data", "Load and annotate mutations first."
            )
            return

        required = {
            "reg_controls": "RegulomeDB random control BED",
            "rbp_controls": "Common-RBP random control BED",
            "clinvar_snvs": "ClinVar pathogenic SNVs",
            "cosmic_snvs": "COSMIC SNVs",
        }
        missing = []
        for key, label in required.items():
            selected = self.paths.get(key)
            path = selected.get().strip() if selected is not None else ""
            if not path:
                missing.append(f"{label}: no file selected")
            elif not os.path.isfile(path):
                missing.append(f"{label}: file not found ({path})")
        if missing:
            messagebox.showwarning(
                "Required Fisher-test inputs missing",
                "Both ClinVar and COSMIC SNV files, plus both random-control BED files, are required.\n\n"
                + "\n".join(missing)
                + "\n\nChoose the dataset folder to auto-detect files or use Upload / Browse."
            )
            return

        try:
            # Run independent Fisher tests for each uploaded SNV source.
            self.clinvar_statistics = []
            self.cosmic_statistics = []
            reg_observed_regions = read_bed(self.paths["reg"].get().strip())
            rbp_observed_regions = read_bed(self.paths["rbp"].get().strip())
            reg_control_regions = read_bed(self.paths["reg_controls"].get().strip())
            rbp_control_regions = read_bed(self.paths["rbp_controls"].get().strip())

            datasets = [
                ("ClinVar", self.paths.get("clinvar_snvs", tk.StringVar()).get().strip()),
                ("COSMIC", self.paths.get("cosmic_snvs", tk.StringVar()).get().strip()),
            ]
            for dataset_name, dataset_path in datasets:
                if not dataset_path or not os.path.isfile(dataset_path):
                    raise FileNotFoundError(f"Required {dataset_name} SNV file is missing: {dataset_path or '[not selected]'}")
                if dataset_name == "ClinVar":
                    snvs = load_clinvar_pathogenic_snvs(dataset_path)
                else:
                    # COSMIC input is expected to be BED/TSV/CSV with chromosome,
                    # start0, end0 as its first three columns (GRCh38 recommended).
                    snvs = load_mutations(dataset_path)
                if not snvs:
                    raise ValueError(f"No valid {dataset_name} SNVs parsed. Check file format and coordinates.")
                stats = [
                    clinvar_region_fisher(snvs, reg_observed_regions, reg_control_regions,
                                        "RegulomeDB region occupancy"),
                    clinvar_region_fisher(snvs, rbp_observed_regions, rbp_control_regions,
                                        "Common-RBP region occupancy")
                ]
                for result in stats:
                    result["Dataset"] = dataset_name
                    # label the target set correctly (the row builder defaults to ClinVar)
                    result["Observed_dataset"] = ("ClinVar pathogenic SNVs" if dataset_name == "ClinVar"
                                                  else "COSMIC SNVs")
                if dataset_name == "ClinVar":
                    self.clinvar_statistics = stats
                else:
                    self.cosmic_statistics = stats

            self.show_statistics()
            self.status.set("Statistical tests completed successfully.")

        except Exception as e:
            messagebox.showerror("Statistics error", str(e))

    # --------------------------------------------------
    # Leave-out, gene-matched permutation test
    # --------------------------------------------------
    def run_leaveout_test(self):
        """Run the leave-out, gene-matched test with the files already selected."""
        if self._leaveout_running:
            messagebox.showinfo("Leave-out test", "The leave-out test is already running.", parent=self)
            return
        if not ML_AVAILABLE:
            messagebox.showerror("numpy missing", "Install numpy first:\n\npython -m pip install numpy", parent=self)
            return
        required = {
            "reg": "RegulomeDB BED (observed regions)",
            "rbp": "Common-RBP BED (observed regions)",
            "mutations": "Mutation BED/TSV (397 shared records)",
            "clinvar_snvs": "ClinVar pathogenic SNVs",
            "cosmic_snvs": "COSMIC SNVs",
        }
        missing = []
        for key, label in required.items():
            selected = self.paths.get(key)
            path = selected.get().strip() if selected is not None else ""
            if not path or not os.path.isfile(path):
                missing.append(label)
        if missing:
            messagebox.showwarning(
                "Leave-out test inputs missing",
                "Select these files first:\n\n" + "\n".join(missing), parent=self)
            return

        extra_folders = [os.path.dirname(self.paths[k].get().strip())
                         for k in ("reg", "rbp", "tss", "mutations") if self.paths.get(k) and self.paths[k].get().strip()]
        extra_folders.append(self.dataset_folder.get().strip())
        gtf_path = find_gencode_gtf(extra_folders)
        if gtf_path and not messagebox.askyesno(
                "GENCODE GTF", f"Use this GENCODE file?\n\n{gtf_path}\n\nChoose 'No' to select a different file.",
                parent=self):
            gtf_path = ""
        if not gtf_path:
            gtf_path = filedialog.askopenfilename(
                parent=self, title="Select the GENCODE GTF (e.g. gencode.v49.annotation.gtf.gz)",
                filetypes=[("GTF", "*.gtf *.gz"), ("All files", "*.*")])
            if not gtf_path:
                return
            if not _is_usable_gtf(gtf_path):
                messagebox.showerror("GENCODE GTF", "Select a complete .gtf or .gtf.gz file "
                                     "(not a .part download).", parent=self)
                return
            try:
                config = _load_config(); config["gencode_gtf"] = gtf_path; _save_config(config)
            except Exception:
                pass

        if not messagebox.askyesno(
                "Leave-out matched test",
                "Run the leave-out, gene-matched permutation test?\n\n"
                "Observed regions: RegulomeDB and Common-RBP BED files\n"
                "Defining positions removed: the mutation BED/TSV records\n"
                "Targets: ClinVar SNVs and COSMIC SNVs\n"
                f"GENCODE: {os.path.basename(gtf_path)}\n\n"
                "1,000 control sets, seed 42, 100 bp buffer. This can take several minutes.",
                parent=self):
            return

        paths = {k: self.paths[k].get().strip() for k in required}
        try:
            region_sets = [
                ("RegulomeDB: " + os.path.basename(paths["reg"]),
                 [(r["chrom"], r["start"], r["end"]) for r in read_bed(paths["reg"])]),
                ("Common-RBP: " + os.path.basename(paths["rbp"]),
                 [(r["chrom"], r["start"], r["end"]) for r in read_bed(paths["rbp"])]),
            ]
            shared = [(m["Chromosome"], m["Start_0based"]) for m in load_mutations(paths["mutations"])]
            clinvar = [(m["Chromosome"], m["Start_0based"])
                       for m in load_clinvar_pathogenic_snvs(paths["clinvar_snvs"])]
            cosmic = [(m["Chromosome"], m["Start_0based"]) for m in load_mutations(paths["cosmic_snvs"])]
        except Exception as exc:
            messagebox.showerror("Leave-out test", f"Could not read the input files:\n{exc}", parent=self)
            return
        target_sets = [("ClinVar: " + os.path.basename(paths["clinvar_snvs"]), clinvar),
                       ("COSMIC: " + os.path.basename(paths["cosmic_snvs"]), cosmic)]

        self.tabs.select(1)
        self.stat_text.insert(
            "end",
            "\n\nLEAVE-OUT, GENE-MATCHED PERMUTATION TEST\n"
            "Shared (defining) positions are removed from the target SNVs; observed regions are compared with "
            "1,000 sets of same-width control windows drawn from exons of the same gene(s).\n\n")
        self.stat_text.see("end")

        def log(message):
            def write(m=message):
                self.stat_text.insert("end", m + "\n")
                self.stat_text.see("end")
            self.after(0, write)

        def work():
            try:
                results = leaveout_matched_test(region_sets, shared, target_sets, gtf_path,
                                                n_sets=1000, seed=42, buffer=100, log=log)
                self.leaveout_results = results
                log("\nLeave-out test finished. Use 'Export leave-out CSV' to save the results.")
                self.after(0, lambda: self.status.set("Leave-out matched test completed."))
            except Exception as exc:
                log(f"\nERROR: {exc}")
                self.after(0, lambda e=exc: messagebox.showerror("Leave-out test failed", str(e), parent=self))
            finally:
                self._leaveout_running = False

        self._leaveout_running = True
        self.status.set("Leave-out matched test running … results appear in the Statistical results tab.")
        threading.Thread(target=work, daemon=True).start()

    def export_leaveout_results(self):
        if not self.leaveout_results:
            messagebox.showwarning("No leave-out results",
                                   "Run the leave-out matched test before exporting.", parent=self)
            return
        self.save_csv(self.leaveout_results, "leaveout_matched_results.csv")

    def show_statistics(self):
        self.stat_text.delete("1.0", "end")

        self.stat_text.tag_configure(
            "significant",
            foreground="green",
            font=("Segoe UI", 10, "bold")
        )
        self.stat_text.tag_configure(
            "not_significant",
            foreground="#B26A00",
            font=("Segoe UI", 10, "bold")
        )

        all_statistics = self.clinvar_statistics + self.cosmic_statistics
        if all_statistics:
            self.stat_text.insert(
                "end",
                "\n\nSEPARATE SNV FISHER ANALYSES\n"
                "Each dataset is tested independently: region occupancy (BED regions hit by >=1 SNV).\n"
                "Fisher table compares observed feature regions against their random-control regions.\n\n"
            )
            for s in all_statistics:
                self.stat_text.insert(
                    "end",
                    f"{s.get('Dataset', 'SNV dataset')} — {s['Feature']}\n"
                    f"  Unique SNVs loaded: {s['ClinVar_unique_SNVs']:,}\n"
                    f"  Observed regions hit: {s['Observed_overlap']:,}/{s['Observed_n']:,} "
                    f"({s['Observed_rate_percent']:.2f}%)\n"
                    f"  Control regions hit: {s['Control_overlap']:,}/{s['Control_n']:,} "
                    f"({s['Control_rate_percent']:.2f}%)\n"
                    f"  {s.get('Dataset', 'SNV dataset')} SNVs overlapping observed regions: "
                    f"{s['ClinVar_SNVs_overlapping_observed_regions']:,}\n"
                    f"  {s.get('Dataset', 'SNV dataset')} SNVs overlapping control regions: "
                    f"{s['ClinVar_SNVs_overlapping_control_regions']:,}\n"
                    f"  Contingency table: {s['Contingency_table']}\n"
                    f"  Odds ratio: {s['Odds_ratio']}\n"
                )
                p2 = s['Two_sided_p_value']
                p1 = s['One_sided_p_value']
                tag2 = "significant" if p2 < 0.05 else "not_significant"
                tag1 = "significant" if p1 < 0.05 else "not_significant"
                self.stat_text.insert("end", f"  Two-sided p-value: {p2:.6g}\n", tag2)
                self.stat_text.insert("end", f"  One-sided enrichment p-value: {p1:.6g}\n\n", tag1)

        # Start at the first report (ClinVar); scroll down for COSMIC reports.
        self.stat_text.see("1.0")
        self.stat_text.yview_moveto(0)


    def export_fisher_results(self):
        """Export all four independent ClinVar/COSMIC Fisher tests to one CSV."""
        rows = list(getattr(self, "clinvar_statistics", []) or [])
        rows.extend(getattr(self, "cosmic_statistics", []) or [])
        if not rows:
            messagebox.showwarning(
                "No Fisher results",
                "Run statistical tests successfully before exporting Fisher results.",
                parent=self
            )
            return

        path = filedialog.asksaveasfilename(
            parent=self,
            title="Export Fisher exact-test results",
            defaultextension=".csv",
            initialfile="fisher_exact_test_results.csv",
            filetypes=[("CSV files", "*.csv")]
        )
        if not path:
            return

        try:
            columns = list(dict.fromkeys(key for row in rows for key in row.keys()))
            with open(path, "w", newline="", encoding="utf-8-sig") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=columns, extrasaction="ignore"
                )
                writer.writeheader()
                writer.writerows(rows)
            messagebox.showinfo(
                "Fisher results exported",
                f"Exported {len(rows)} Fisher-test result rows to:\n{path}",
                parent=self
            )
        except Exception as exc:
            messagebox.showerror(
                "Fisher export failed", str(exc), parent=self
            )

    def save_csv(self, rows, default_name):
        if not rows:
            messagebox.showwarning("No results", "Nothing to export.")
            return

        path = filedialog.asksaveasfilename(
            defaultextension=".csv",
            initialfile=default_name,
            filetypes=[("CSV files", "*.csv")]
        )

        if not path:
            return

        columns = list(dict.fromkeys(
            key for row in rows for key in row.keys()
        ))

        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as f:
                writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
                writer.writeheader()
                writer.writerows(rows)
        except OSError as e:
            messagebox.showerror("Export error", f"Could not save file:\n{e}")
            return

        messagebox.showinfo("Export complete", f"Saved:\n{path}")


    # --------------------------------------------------
    # ML region-overlap prediction window
    # --------------------------------------------------
    def open_ml_predictor(self):
        """Train a cancer-type classifier using verified labels and regulatory/RBP annotations."""
        if not ML_AVAILABLE:
            messagebox.showerror(
                "ML packages missing",
                "Install the ML dependencies first:\n\n"
                "python -m pip install pandas numpy scikit-learn"
            )
            return

        if not self.results:
            self.load_and_annotate()
        if not self.results:
            messagebox.showwarning(
                "No annotated regions",
                "No annotated regions are available. Load the intended mutation BED/TSV and reference files first.",
                parent=self
            )
            return

        try:
            data = pd.DataFrame(self.results).copy()
            if "Candidate_match" in data.columns:
                candidate_mask = ~data["Candidate_match"].astype(str).str.strip().str.upper().isin(
                    {"NO", "FALSE", "0"}
                )
                data = data.loc[candidate_mask].copy()
            if data.empty:
                raise ValueError("No candidate rows are available for training.")

            # Cancer type is an observed source label; never synthesize labels.
            required = [
                "Cancer_type", "Gene", "Chromosome", "Start_0based", "End_0based",
                "RegulomeDB_overlap", "RegulomeDB_details",
                "Common_RBP_overlap", "Common_RBP_details"
            ]
            missing = [c for c in required if c not in data.columns]
            if missing:
                raise ValueError(
                    "Cancer-type training is missing required columns: "
                    + ", ".join(missing)
                )

            data["Cancer_type"] = data["Cancer_type"].astype(str).str.strip()
            invalid_labels = data["Cancer_type"].isin(
                {"", "nan", "NaN", "None", "UNKNOWN", "NA", "N/A"}
            )
            excluded_missing_labels = int(invalid_labels.sum())

            def normalize_overlap(series):
                values = series.astype(str).str.strip().str.upper()
                mapping = {
                    "YES": 1, "Y": 1, "TRUE": 1, "1": 1, "OVERLAP": 1, "OVERLAPPED": 1,
                    "NO": 0, "N": 0, "FALSE": 0, "0": 0, "NONE": 0, "NO OVERLAP": 0
                }
                return values.map(mapping)

            data["RBP_overlap_ml"] = normalize_overlap(data["Common_RBP_overlap"])
            data["RegulomeDB_overlap_ml"] = normalize_overlap(data["RegulomeDB_overlap"])
            data["TSS_overlap_ml"] = normalize_overlap(data["TSS_overlap"])
            if "TSS_count" not in data:
                data["TSS_count"] = 0
            data["TSS_count"] = pd.to_numeric(data["TSS_count"], errors="coerce")
            unknown_annotation_mask = (
                data["RBP_overlap_ml"].isna() | data["RegulomeDB_overlap_ml"].isna()
            )
            excluded_unknown_annotations = int((~invalid_labels & unknown_annotation_mask).sum())

            data["Chromosome"] = data["Chromosome"].fillna("unknown").astype(str).map(norm_chr)
            data["Gene"] = (
                data["Gene"].fillna("").astype(str).str.strip()
                .replace({"nan": "", "None": ""})
            )
            data["Start_0based"] = pd.to_numeric(data["Start_0based"], errors="coerce")
            data["End_0based"] = pd.to_numeric(data["End_0based"], errors="coerce")
            # Count is retained, when present, for descriptive display only.
            # It is deliberately not required and is never used as a model feature.
            if "Count" in data.columns:
                data["Count"] = pd.to_numeric(data["Count"], errors="coerce")
            else:
                data["Count"] = np.nan

            # REF and ALT are optional categorical variant features.
            # They are available when the selected mutation BED uses the
            # 8-column allele-aware layout:
            # chr, start, end, REF, ALT, gene, cancer_type, count.
            # Legacy six-column BEDs remain supported; their allele fields
            # are treated as missing and REF/ALT configurations are omitted.
            valid_alleles = {"A", "C", "G", "T"}
            for allele_col in ("Ref", "Alt"):
                if allele_col not in data.columns:
                    data[allele_col] = np.nan
                allele_values = (
                    data[allele_col].fillna("").astype(str).str.strip().str.upper()
                )
                data[allele_col] = allele_values.where(
                    allele_values.isin(valid_alleles), np.nan
                )

            invalid_coordinates = data["Start_0based"].isna() | data["End_0based"].isna()
            data["Gene"] = data["Gene"].str.replace(
                r"\s*\(from overlapping TSS BED\)$", "", regex=True, case=False
            ).str.strip()
            gene_upper = data["Gene"].astype(str).str.upper().str.strip()
            unresolved_gene_mask = (
                gene_upper.isin({"", "NAN", "NONE", "UNKNOWN", "NA", "N/A", "MULTIPLE_GENES"})
                | gene_upper.str.contains(r"[;,|]", regex=True)
            )
            excluded_unresolved_gene_rows = int(
                (~invalid_labels & ~unknown_annotation_mask & ~invalid_coordinates
                 & unresolved_gene_mask).sum()
            )
            data = data.loc[
                ~invalid_labels & ~unknown_annotation_mask & ~invalid_coordinates
                & ~unresolved_gene_mask
            ].copy()
            if data.empty:
                raise ValueError(
                    "No eligible records remain after checking labels, coordinates and RBP/RegulomeDB annotations."
                )

            def count_sites(value):
                if pd.isna(value) or not str(value).strip():
                    return 0
                return sum(1 for item in str(value).split(";") if item.strip())

            # These site counts mirror the earlier Gradient Boosting experiment.
            data["RBP_site_count"] = data["Common_RBP_details"].map(count_sites).astype(float)
            data["RegulomeDB_site_count"] = data["RegulomeDB_details"].map(count_sites).astype(float)

            # Keep the complete annotation-valid set for the separate coverage export.
            coverage_data = data.copy()

            data["_coordinate_group"] = (
                data["Chromosome"].astype(str) + ":"
                + data["Start_0based"].astype(int).astype(str) + "-"
                + data["End_0based"].astype(int).astype(str)
            )
            unique_coordinate_counts = data.groupby("Cancer_type")["_coordinate_group"].nunique()
            MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS = 10
            eligible_classes = unique_coordinate_counts[
                unique_coordinate_counts >= MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS
            ].index
            excluded_rare_class_counts = unique_coordinate_counts[
                unique_coordinate_counts < MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS
            ]
            excluded_rare_rows = int(
                data["Cancer_type"].isin(excluded_rare_class_counts.index).sum()
            )
            data = data[data["Cancer_type"].isin(eligible_classes)].copy()
            # The saved reference experiment used records_sorted_by_gene_cancer_type.csv
            # order. Reproduce that row order for deterministic fold/model comparison.
            data = data.sort_values(["Gene", "Cancer_type"], kind="mergesort").reset_index(drop=True)
            if data.empty or data["Cancer_type"].nunique() < 2:
                raise ValueError(
                    "At least two cancer types must each have five or more unique genomic variants. "
                    "Do not merge unrelated cancer labels to meet this threshold."
                )

            # Descriptive mutation ranking: unique coordinates per cancer type.
            unique_variants = data.drop_duplicates(
                subset=["Cancer_type", "Chromosome", "Start_0based", "End_0based"]
            )
            cancer_mutation_totals = (
                unique_variants.groupby("Cancer_type").size().astype(int).to_dict()
            )

            y = data["Cancer_type"].astype(str)
            class_counts = y.value_counts()
            classes = sorted(y.unique())

            baseline_features = ["Chromosome", "Gene", "Start_0based"]
            rbp_features = ["RBP_overlap_ml", "RBP_site_count"]
            regulome_features = ["RegulomeDB_overlap_ml", "RegulomeDB_site_count"]
            tss_features = ["TSS_overlap_ml", "TSS_count"]
            # Count/PatientCount is excluded from every predictive configuration.
            # These configurations isolate the contribution of RBP, RegulomeDB and TSS features.
            model_configurations = {
                "A — Baseline": baseline_features,
                "B — Baseline + RBP": baseline_features + rbp_features,
                "C — Baseline + RegulomeDB": baseline_features + regulome_features,
                "D — Baseline + RBP + RegulomeDB": baseline_features + rbp_features + regulome_features,
                "E — Baseline + RBP + RegulomeDB + TSS": baseline_features + rbp_features + regulome_features + tss_features,
            }

            # Two additional ablations isolate the predictive contribution of
            # the source REF and ALT nucleotide. Only add a configuration when
            # at least two valid nucleotide categories are present in the
            # eligible training data; otherwise the feature cannot discriminate.
            ref_category_count = int(data["Ref"].nunique(dropna=True))
            alt_category_count = int(data["Alt"].nunique(dropna=True))
            allele_configuration_notes = []
            if ref_category_count >= 2:
                model_configurations["F — Baseline + REF"] = baseline_features + ["Ref"]
            else:
                allele_configuration_notes.append(
                    f"REF configuration omitted: only {ref_category_count} valid REF category/categories found."
                )
            if alt_category_count >= 2:
                model_configurations["G — Baseline + ALT"] = baseline_features + ["Alt"]
            else:
                allele_configuration_notes.append(
                    f"ALT configuration omitted: only {alt_category_count} valid ALT category/categories found."
                )
            # Evaluate all configurations first; the final prediction model is selected after coordinate-grouped CV scoring.
            features = model_configurations["D — Baseline + RBP + RegulomeDB"]
            categorical = ["Chromosome", "Gene"]
            numeric = [c for c in features if c not in categorical]
            X = data[features].copy()

            def build_gradient_boosting(selected_features):
                cat_cols = [c for c in ["Chromosome", "Gene", "Ref", "Alt"] if c in selected_features]
                num_cols = [c for c in selected_features if c not in cat_cols]
                transformers = []
                if cat_cols:
                    transformers.append((
                        "cat",
                        Pipeline([
                            ("imputer", SimpleImputer(strategy="most_frequent")),
                            ("onehot", OneHotEncoder(handle_unknown="ignore"))
                        ]),
                        cat_cols
                    ))
                if num_cols:
                    transformers.append((
                        "num",
                        Pipeline([
                            ("imputer", SimpleImputer(strategy="median")),
                            ("scaler", StandardScaler())
                        ]),
                        num_cols
                    ))
                return Pipeline([
                    ("preprocess", ColumnTransformer(transformers, remainder="drop")),
                    ("classifier", GradientBoostingClassifier(
                        n_estimators=100, learning_rate=0.03, max_depth=3,
                        random_state=42
                    ))
                ])

            # Keep ordinary stratified 10-fold CV as a secondary benchmark.
            STRATIFIED_VALIDATION_NAME = "10-fold StratifiedKFold (benchmark)"
            GENE_GROUPED_VALIDATION_NAME = "10-fold StratifiedGroupKFold by Gene (secondary)"
            COORDINATE_GROUPED_VALIDATION_NAME = "10-fold StratifiedGroupKFold by Coordinate (primary)"
            stratified_splits = list(
                StratifiedKFold(n_splits=10, shuffle=True, random_state=42).split(X, y)
            )

            # Primary validation: all records from a gene must remain in one fold.
            if StratifiedGroupKFold is None:
                raise RuntimeError(
                    "Gene-grouped validation requires scikit-learn 1.1 or newer. "
                    "Upgrade with: python -m pip install --upgrade scikit-learn"
                )
            gene_groups = data["Gene"].astype(str).str.strip().str.upper()
            number_of_gene_groups = int(gene_groups.nunique())
            if number_of_gene_groups < 10:
                raise ValueError(
                    f"Gene-grouped 10-fold CV needs at least 10 distinct gene groups; "
                    f"only {number_of_gene_groups} are available after filtering."
                )
            grouped_splitter = StratifiedGroupKFold(
                n_splits=10, shuffle=True, random_state=42
            )
            gene_grouped_splits = list(grouped_splitter.split(X, y, groups=gene_groups))
            for fold_number, (train_idx, test_idx) in enumerate(gene_grouped_splits, start=1):
                train_genes = set(gene_groups.iloc[train_idx])
                test_genes = set(gene_groups.iloc[test_idx])
                overlap_genes = train_genes.intersection(test_genes)
                if overlap_genes:
                    raise RuntimeError(
                        f"Gene leakage detected in grouped fold {fold_number}: "
                        f"{len(overlap_genes)} genes occur in both train and validation."
                    )
                missing_train_classes = sorted(set(classes) - set(y.iloc[train_idx]))
                if missing_train_classes:
                    preview = ", ".join(missing_train_classes[:8])
                    raise ValueError(
                        f"Gene-grouped fold {fold_number} has cancer class(es) absent from "
                        f"training: {preview}. Ten-fold gene-grouped evaluation is not "
                        "reliable for this class/gene distribution. Consider fewer folds "
                        "only if justified and report the change explicitly."
                    )

            # PRIMARY validation: all records sharing one genomic coordinate
            # (chromosome + start + end) stay in the same fold, so no variant
            # position is seen in both training and validation.
            coordinate_groups = data["_coordinate_group"].astype(str)
            number_of_coordinate_groups = int(coordinate_groups.nunique())
            coordinate_splitter = StratifiedGroupKFold(
                n_splits=10, shuffle=True, random_state=42
            )
            coordinate_grouped_splits = list(
                coordinate_splitter.split(X, y, groups=coordinate_groups)
            )
            test_records_with_seen_gene = 0
            for fold_number, (train_idx, test_idx) in enumerate(coordinate_grouped_splits, start=1):
                overlap_coordinates = set(coordinate_groups.iloc[train_idx]).intersection(
                    set(coordinate_groups.iloc[test_idx])
                )
                if overlap_coordinates:
                    raise RuntimeError(
                        f"Coordinate leakage detected in grouped fold {fold_number}: "
                        f"{len(overlap_coordinates)} coordinates occur in both train and validation."
                    )
                missing_train_classes = sorted(set(classes) - set(y.iloc[train_idx]))
                if missing_train_classes:
                    raise ValueError(
                        f"Coordinate-grouped fold {fold_number} has cancer class(es) absent "
                        f"from training: {', '.join(missing_train_classes[:8])}."
                    )
                train_gene_set = set(gene_groups.iloc[train_idx])
                test_records_with_seen_gene += int(
                    gene_groups.iloc[test_idx].isin(train_gene_set).sum()
                )

            comparison_rows = []
            historical_results = {}
            fold_metric_rows = []
            # Retain pooled out-of-fold predictions for every configuration so
            # per-class recall and confusion-matrix exports are calculated from
            # exactly the same validation run as the headline CV metrics.
            oof_predictions_by_configuration = {}
            # Keep the pooled out-of-fold probability matrix as well as labels.
            # These probabilities are needed to reproduce multiclass ROC curves.
            oof_probabilities_by_configuration = {}

            def evaluate_configuration(configuration_name, selected_features, splits, validation_name):
                candidate_model = build_gradient_boosting(selected_features)
                oof_pred = np.empty(len(y), dtype=object)
                oof_pred[:] = None
                probability_matrix = np.zeros((len(y), len(classes)), dtype=float)
                absent_training_classes = 0
                fold_rows = []

                for fold_number, (train_idx, test_idx) in enumerate(splits, start=1):
                    y_train = y.iloc[train_idx]
                    y_test = y.iloc[test_idx]
                    absent_training_classes += len(set(classes) - set(y_train))
                    candidate_model.fit(
                        data.iloc[train_idx][selected_features], y_train
                    )
                    fold_pred = candidate_model.predict(data.iloc[test_idx][selected_features])
                    oof_pred[test_idx] = fold_pred
                    fold_probs = candidate_model.predict_proba(
                        data.iloc[test_idx][selected_features]
                    )
                    try:
                        fold_auc = float(roc_auc_score(
                            y_test, fold_probs, labels=list(candidate_model.named_steps["classifier"].classes_),
                            multi_class="ovr", average="macro"
                        ))
                    except ValueError:
                        fold_auc = np.nan
                    fold_row = {
                        "Validation": validation_name,
                        "Feature_Configuration": configuration_name,
                        "Fold": fold_number,
                        "Train_records": int(len(train_idx)),
                        "Validation_records": int(len(test_idx)),
                        "Accuracy": float(accuracy_score(y_test, fold_pred)),
                        "Balanced_Accuracy": float(balanced_accuracy_score(y_test, fold_pred)),
                        "Macro_F1": float(f1_score(y_test, fold_pred, labels=classes, average="macro", zero_division=0)),
                        "Macro_ROC_AUC_OvR": fold_auc,
                    }
                    fold_rows.append(fold_row)
                    fold_metric_rows.append(fold_row)
                    fold_classes = candidate_model.named_steps["classifier"].classes_
                    for j, class_name in enumerate(fold_classes):
                        probability_matrix[test_idx, classes.index(class_name)] = fold_probs[:, j]

                if any(value is None for value in oof_pred):
                    raise ValueError(f"{validation_name}: some records did not receive OOF predictions.")

                try:
                    macro_auc = float(roc_auc_score(
                        y, probability_matrix, labels=classes,
                        multi_class="ovr", average="macro"
                    ))
                except ValueError:
                    macro_auc = np.nan

                oof_predictions_by_configuration[(validation_name, configuration_name)] = [
                    str(value) for value in oof_pred
                ]
                oof_probabilities_by_configuration[(validation_name, configuration_name)] = (
                    probability_matrix.copy()
                )

                result = {
                    "Validation": validation_name,
                    "Feature_Configuration": configuration_name,
                    "Records": int(len(data)),
                    "Cancer_Types": int(len(classes)),
                    "Accuracy": float(accuracy_score(y, oof_pred)),
                    "Balanced_Accuracy": float(balanced_accuracy_score(y, oof_pred)),
                    "Macro_F1": float(f1_score(y, oof_pred, labels=classes, average="macro", zero_division=0)),
                    "Macro_ROC_AUC_OvR": macro_auc,
                    "Absent_class_training_fold_instances": int(absent_training_classes),
                    "PatientCount_used_as_feature": ("Count" in selected_features),
                    "Random_state": 42,
                }
                for metric in ("Accuracy", "Balanced_Accuracy", "Macro_F1", "Macro_ROC_AUC_OvR"):
                    vals = np.asarray([fr[metric] for fr in fold_rows], dtype=float)
                    vals = vals[np.isfinite(vals)]
                    result[f"Fold_mean_{metric}"] = float(np.mean(vals)) if len(vals) else np.nan
                    result[f"Fold_std_{metric}"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan
                result["Fold_count"] = len(fold_rows)
                comparison_rows.append(result)
                return result

            stratified_results = {}
            gene_grouped_results = {}
            coordinate_grouped_results = {}
            for config_name, config_features in model_configurations.items():
                stratified_results[config_name] = evaluate_configuration(
                    config_name, config_features, stratified_splits,
                    STRATIFIED_VALIDATION_NAME
                )
                gene_grouped_results[config_name] = evaluate_configuration(
                    config_name, config_features, gene_grouped_splits,
                    GENE_GROUPED_VALIDATION_NAME
                )
                coordinate_grouped_results[config_name] = evaluate_configuration(
                    config_name, config_features, coordinate_grouped_splits,
                    COORDINATE_GROUPED_VALIDATION_NAME
                )

            # The primary model/configuration is selected only from coordinate-grouped OOF metrics.
            historical_results = coordinate_grouped_results

            # Identify all tied leaders rather than silently choosing the first item
            # in dictionary order. The deployed model is accuracy-first; when two or
            # more configurations tie on accuracy, Macro-F1 breaks the tie. This makes
            # the selection transparent and reproducible for the benchmark shown.
            def tied_leaders(metric_name, ignore_non_finite=False):
                valid = {
                    name: historical_results[name][metric_name]
                    for name in model_configurations
                    if (not ignore_non_finite or
                        np.isfinite(historical_results[name][metric_name]))
                }
                if not valid:
                    return [], float("nan")
                best_value = max(valid.values())
                winners = [
                    name for name in model_configurations
                    if name in valid and np.isclose(
                        valid[name], best_value, rtol=0.0, atol=1e-12
                    )
                ]
                return winners, float(best_value)

            best_accuracy_names, best_accuracy_value = tied_leaders("Accuracy")
            best_macro_f1_names, best_macro_f1_value = tied_leaders("Macro_F1")
            best_macro_auc_names, best_macro_auc_value = tied_leaders(
                "Macro_ROC_AUC_OvR", ignore_non_finite=True
            )
            best_accuracy_name = "; ".join(best_accuracy_names)
            best_macro_f1_name = "; ".join(best_macro_f1_names)
            best_macro_auc_name = "; ".join(best_macro_auc_names)

            # Select the accuracy leader. If accuracy is tied, choose the leader
            # with the highest Macro-F1 (and then ROC-AUC as a final tie-break).
            primary_name = max(
                best_accuracy_names,
                key=lambda name: (
                    historical_results[name]["Macro_F1"],
                    historical_results[name]["Macro_ROC_AUC_OvR"]
                    if np.isfinite(historical_results[name]["Macro_ROC_AUC_OvR"])
                    else -np.inf,
                ),
            )
            if primary_name in best_macro_f1_names:
                selection_reason = "highest Accuracy and highest Macro-F1"
            elif len(best_accuracy_names) > 1:
                selection_reason = "accuracy leader selected by Macro-F1 tie-break"
            else:
                selection_reason = "highest-accuracy configuration; Macro-F1 leader reported separately"
            # Ensure the deployed model and prediction form use the same selected feature set.
            features = model_configurations[primary_name]
            X = data[features].copy()
            primary_result = historical_results[primary_name]

            # Detailed classification diagnostics for the selected primary model.
            # Rows in the confusion matrix are true classes; columns are predicted.
            primary_oof_predictions = oof_predictions_by_configuration[(
                COORDINATE_GROUPED_VALIDATION_NAME, primary_name
            )]
            primary_oof_probabilities = oof_probabilities_by_configuration[(
                COORDINATE_GROUPED_VALIDATION_NAME, primary_name
            )]
            primary_confusion_matrix = confusion_matrix(
                y.astype(str), primary_oof_predictions, labels=classes
            )
            primary_class_precisions = precision_score(
                y.astype(str), primary_oof_predictions,
                labels=classes, average=None, zero_division=0
            )
            primary_class_recalls = recall_score(
                y.astype(str), primary_oof_predictions,
                labels=classes, average=None, zero_division=0
            )
            primary_class_f1 = f1_score(
                y.astype(str), primary_oof_predictions,
                labels=classes, average=None, zero_division=0
            )
            per_class_recall_rows = []
            for class_index, class_name in enumerate(classes):
                support = int((y.astype(str) == class_name).sum())
                correct = int(primary_confusion_matrix[class_index, class_index])
                predicted_count = int(primary_confusion_matrix[:, class_index].sum())
                precision_value = float(primary_class_precisions[class_index])
                recall_value = float(primary_class_recalls[class_index])
                f1_value = float(primary_class_f1[class_index])
                per_class_recall_rows.append({
                    "Cancer_type": class_name,
                    "Support_true_records": support,
                    "Correct_predictions": correct,
                    "Predicted_records": predicted_count,
                    "Precision": precision_value,
                    "Precision_percent": 100.0 * precision_value,
                    "Recall": recall_value,
                    "Recall_percent": 100.0 * recall_value,
                    "F1_score": f1_value,
                    "F1_percent": 100.0 * f1_value,
                    "Feature_configuration": primary_name,
                    "Validation": "Pooled 10-fold StratifiedGroupKFold OOF (Coordinate groups)",
                })

            confusion_matrix_frame = pd.DataFrame(
                primary_confusion_matrix,
                index=classes,
                columns=classes
            )
            confusion_matrix_frame.index.name = "True_cancer_type"
            confusion_matrix_frame.columns = [f"Predicted: {label}" for label in classes]

            cv_metrics = {
                "Target": "Cancer_type",
                "Target_label_source": "Observed Cancer_type column in input mutation BED/TSV",
                "Records_used": int(len(data)),
                "Cancer_types_used": int(len(classes)),
                "Minimum_unique_variants_per_cancer_type": MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS,
                "Excluded_missing_cancer_type": excluded_missing_labels,
                "Excluded_unknown_RBP_or_RegulomeDB": excluded_unknown_annotations,
                "Excluded_under_supported_rows": excluded_rare_rows,
                "Model": "GradientBoostingClassifier",
                "Primary_feature_configuration": primary_name,
                "Best_accuracy_configuration": best_accuracy_name,
                "Best_macro_f1_configuration": best_macro_f1_name,
                "Best_macro_roc_auc_configuration": best_macro_auc_name,
                "Prediction_configuration_selection_rule": "Highest Accuracy; Macro-F1 breaks Accuracy ties; Macro ROC-AUC breaks remaining ties",
                "Features": ";".join(features),
                "REF_valid_categories": ref_category_count,
                "ALT_valid_categories": alt_category_count,
                "REF_configuration_evaluated": "F — Baseline + REF" in model_configurations,
                "ALT_configuration_evaluated": "G — Baseline + ALT" in model_configurations,
                "Allele_feature_source": "COSMIC REF/ALT columns retained from Stage 1 coordinate intersection; REF/ALT are not Stage 1 matching conditions",
                "PatientCount_used_as_feature": False,
                "PatientCount_excluded_from_all_predictive_configurations": True,
                "Gene_grouping_column": "Gene",
                "Number_of_distinct_gene_groups": number_of_gene_groups,
                "Excluded_unresolved_or_ambiguous_gene_rows": excluded_unresolved_gene_rows,
                "Best_model_parameters": "n_estimators=100; learning_rate=0.03; max_depth=3; random_state=42",
                "Primary_validation_method": "10-fold StratifiedGroupKFold grouped by Coordinate (chromosome:start-end); shuffle=True; random_state=42",
                "Secondary_validation_method": "10-fold StratifiedGroupKFold grouped by Gene; shuffle=True; random_state=42",
                "Benchmark_validation_method": "10-fold StratifiedKFold; shuffle=True; random_state=42",
                "Number_of_distinct_coordinate_groups": number_of_coordinate_groups,
                "Coordinate_grouped_folds": len(coordinate_grouped_splits),
                "Primary_test_records_whose_gene_occurs_in_training": test_records_with_seen_gene,
                "Gene_grouped_folds": len(gene_grouped_splits),
                "Stratified_folds": len(stratified_splits),
                "Fold_metric_rows": len(fold_metric_rows),
                "Fold_metric_export": "Per-fold metrics are included in CV metrics CSV",
                "Accuracy": primary_result["Accuracy"],
                "Balanced_accuracy": primary_result["Balanced_Accuracy"],
                "Per_class_classification_report_rows": len(per_class_recall_rows),
                "Confusion_matrix_classes": len(classes),
                "Macro_F1": primary_result["Macro_F1"],
                "Macro_ROC_AUC_OvR": primary_result["Macro_ROC_AUC_OvR"],
                "Mutation_count_ranking": "Unique chromosome/start/end coordinates per cancer type",
                "Historical_comparison": str(comparison_rows),
            }
            short_config = lambda name: name.split(" — ", 1)[0]
            accuracy_winner_codes = ", ".join(short_config(n) for n in best_accuracy_names)
            f1_winner_codes = ", ".join(short_config(n) for n in best_macro_f1_names)
            auc_winner_codes = ", ".join(short_config(n) for n in best_macro_auc_names)
            header_line = "Feature configuration                 Accuracy   Balanced Acc   Macro-F1   Macro ROC-AUC"
            def table_lines(results_dict):
                return [
                    f"{name:<38} {results_dict[name]['Accuracy']:.2%}     {results_dict[name]['Balanced_Accuracy']:.2%}          "
                    f"{results_dict[name]['Macro_F1']:.4f}     {results_dict[name]['Macro_ROC_AUC_OvR']:.4f}"
                    for name in model_configurations
                ]
            comparison_lines = [
                ("PRIMARY: 10-fold coordinate-grouped StratifiedGroupKFold (same genomic "
                 "coordinate never appears in train and validation)"),
                (f"Coordinate groups: {number_of_coordinate_groups} | validation records whose gene "
                 f"also occurs in training: {test_records_with_seen_gene} of {len(data)}"),
                (f"Selected prediction model: {short_config(primary_name)} ({selection_reason})"),
                (f"Best coordinate-grouped Accuracy: {accuracy_winner_codes} ({best_accuracy_value:.2%}) | "
                 f"Best Macro-F1: {f1_winner_codes} ({best_macro_f1_value:.4f}) | "
                 f"Best Macro ROC-AUC: {auc_winner_codes} ({best_macro_auc_value:.4f})"),
                header_line,
            ] + table_lines(coordinate_grouped_results) + [
                "",
                "SECONDARY: 10-fold gene-grouped StratifiedGroupKFold (scope check: unseen genes)",
                header_line,
            ] + table_lines(gene_grouped_results) + [
                "",
                "BENCHMARK: ordinary 10-fold StratifiedKFold (no grouping)",
                header_line,
            ] + table_lines(stratified_results)
            comparison_display = "\n".join(comparison_lines)
            cv_summary = (
                f"{len(classes)}-class classification on {len(data)} gene-annotated records across "
                f"{number_of_coordinate_groups} coordinate groups and {number_of_gene_groups} gene groups. "
                f"Primary metrics use 10-fold coordinate-grouped "
                f"StratifiedGroupKFold. Selected prediction model: {short_config(primary_name)} — "
                f"{primary_result['Accuracy']:.2%} accuracy, "
                f"{primary_result['Balanced_Accuracy']:.2%} balanced accuracy, and "
                f"{primary_result['Macro_F1']:.4f} Macro-F1 ({selection_reason}). "
                "Gene-grouped CV (unseen genes) is reported as a secondary scope check; the classifier is intended for genes represented in the training data."
            )
            MIN_RECORDS_PER_CANCER_CLASS = MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS
            # Fit deployable model only after label and feature checks have passed.
            model = build_gradient_boosting(features)
            model.fit(X, y)
            # This median is used only as a descriptive fallback in the Count display.
            # It is never passed to the classifier.
            count_values = pd.to_numeric(data["Count"], errors="coerce")
            count_reference_value = float(count_values.median()) if count_values.notna().any() else float("nan")
            count_reference_display = (
                f"{count_reference_value:.3g}" if np.isfinite(count_reference_value) else "unavailable"
            )
            model_classes = list(model.named_steps["classifier"].classes_)
            target_name = "Cancer type"
        except Exception as e:
            messagebox.showerror("Could not prepare cancer-type model", str(e), parent=self)
            return

        win = tk.Toplevel(self)
        win.title("ML Prediction — Cancer-Type Classification")
        win.resizable(True, True)
        win.transient(self)

        # Fit the prediction window inside the available desktop area so the
        # bottom is not hidden behind the taskbar or outside the monitor.
        win.update_idletasks()
        screen_w = win.winfo_screenwidth()
        screen_h = win.winfo_screenheight()
        window_w = min(1500, max(1000, screen_w - 60))
        window_h = min(760, max(560, screen_h - 140))
        window_x = max(0, (screen_w - window_w) // 2)
        win.geometry(f"{window_w}x{window_h}+{window_x}+20")
        win.minsize(min(950, window_w), min(540, window_h))

        # The toolbar has more actions than fit on some screens. Give it an
        # independent horizontal scrollbar so every export button remains
        # reachable without widening the whole window.
        toolbar_host = ttk.Frame(win)
        toolbar_host.pack(side="top", fill="x", padx=14, pady=(6, 4))
        toolbar_canvas = tk.Canvas(toolbar_host, height=42, highlightthickness=0)
        toolbar_xscroll = ttk.Scrollbar(
            toolbar_host, orient="horizontal", command=toolbar_canvas.xview
        )
        toolbar_canvas.configure(xscrollcommand=toolbar_xscroll.set)
        toolbar_canvas.pack(side="top", fill="x", expand=False)
        toolbar_xscroll.pack(side="top", fill="x")
        buttons = ttk.Frame(toolbar_canvas)
        toolbar_window = toolbar_canvas.create_window(
            (0, 0), window=buttons, anchor="nw"
        )
        buttons.bind(
            "<Configure>",
            lambda _e: toolbar_canvas.configure(
                scrollregion=toolbar_canvas.bbox("all")
            )
        )
        toolbar_canvas.bind(
            "<Configure>",
            lambda e: toolbar_canvas.itemconfigure(
                toolbar_window, height=e.height
            )
        )

        scroll_host = ttk.Frame(win)
        scroll_host.pack(side="top", fill="both", expand=True)
        page_canvas = tk.Canvas(scroll_host, highlightthickness=0)
        page_scrollbar = ttk.Scrollbar(scroll_host, orient="vertical", command=page_canvas.yview)
        page_canvas.configure(yscrollcommand=page_scrollbar.set)
        page_scrollbar.pack(side="right", fill="y")
        page_canvas.pack(side="left", fill="both", expand=True)
        page_content = ttk.Frame(page_canvas)
        page_window = page_canvas.create_window((0, 0), window=page_content, anchor="nw")
        page_content.bind("<Configure>", lambda _e: page_canvas.configure(scrollregion=page_canvas.bbox("all")))
        page_canvas.bind("<Configure>", lambda e: page_canvas.itemconfigure(page_window, width=e.width))
        def _ml_mousewheel(event):
            if getattr(event, "delta", 0):
                page_canvas.yview_scroll(int(-event.delta / 120), "units")
            return "break"
        page_canvas.bind_all("<MouseWheel>", _ml_mousewheel)
        page_canvas.bind_all("<Button-4>", lambda _e: page_canvas.yview_scroll(-1, "units"))
        page_canvas.bind_all("<Button-5>", lambda _e: page_canvas.yview_scroll(1, "units"))

        ttk.Label(
            page_content,
            text=(f"Cancer-Type Classification — Prediction Configuration "
                  f"{primary_name.split(' — ', 1)[0]}"),
            font=("Segoe UI", 15, "bold")
        ).pack(anchor="w", padx=14, pady=(12, 4))
        ttk.Label(
            page_content,
            text=(f"Multiclass Gradient Boosting fitted on {len(X)} records across {len(class_counts)} cancer types. "
                  f"REF categories: {ref_category_count}; ALT categories: {alt_category_count}. "
                  f"Each cancer type has at least {MIN_UNIQUE_VARIANTS_PER_CANCER_CLASS} unique genomic variants; "
                  f"{excluded_rare_rows} rows from under-supported types and "
                  f"{excluded_unresolved_gene_rows} rows without one unambiguous gene were excluded. "
                  "Count/PatientCount is excluded from every predictive feature set. REF and ALT are evaluated as separate categorical features when an 8-column allele-aware BED is loaded."),
            wraplength=1120
        ).pack(anchor="w", padx=14, pady=4)
        feature_labels = {
            "Chromosome": "chromosome", "Gene": "gene", "Start_0based": "start",
            "RBP_overlap_ml": "RBP overlap", "RBP_site_count": "RBP site count",
            "RegulomeDB_overlap_ml": "RegulomeDB overlap",
            "RegulomeDB_site_count": "RegulomeDB site count",
            "TSS_overlap_ml": "TSS overlap", "TSS_count": "TSS interval count",
            "Ref": "reference allele (REF)", "Alt": "alternate allele (ALT)",
        }
        selected_feature_text = ", ".join(feature_labels.get(f, f) for f in features)
        ttk.Label(
            page_content,
            text=("Enter chromosome and BED-style coordinates (0-based start, end-exclusive). "
                  f"Selected configuration {primary_name.split(' — ', 1)[0]} uses: {selected_feature_text}. "
                  "Gene is used as a model feature and as the cross-validation grouping variable. Training excludes records with missing or ambiguous gene annotation; resolve the gene from GENCODE/TSS when possible. "
                  "Direct RBP/RegulomeDB overlap and TSS annotations are fetched from the configured reference files. "
                  "Predictions are research estimates, not clinical diagnoses."),
            wraplength=1120
        ).pack(anchor="w", padx=14, pady=(0, 10))

        validation_box = ttk.LabelFrame(
            page_content, text="Gradient Boosting — Coordinate-grouped 10-fold CV (primary) + gene-grouped (secondary) + ordinary 10-fold CV (benchmark)"
        )
        validation_box.pack(fill="x", padx=14, pady=(0, 3))

        # Build a persistent, readable metrics block. A Text widget avoids the blank
        # StringVar/ttk.Label display some Windows/Tk builds showed for long summaries.
        validation_display = (
            f"{cv_summary}\n"
            f"Usable rows: {len(X)} | Excluded missing labels: {excluded_missing_labels} | "
            f"Excluded unknown annotations: {excluded_unknown_annotations}\n"
            "Count/PatientCount used as an ML feature: NO — excluded from all configurations\n"
            f"Allele feature availability: REF={ref_category_count} valid categories; ALT={alt_category_count} valid categories\n"
            + ("\n".join(allele_configuration_notes) + "\n" if allele_configuration_notes else "")
            + f"Gene groups: {number_of_gene_groups} | Unresolved/ambiguous-gene rows excluded: {excluded_unresolved_gene_rows}\n\n"
            + f"{comparison_display}"
        )
        # Some externally supplied benchmark text contains literal backslash-n sequences.
        # Normalize those too, so the Tkinter report always displays true line breaks.
        validation_display = validation_display.replace("\\n", "\n")

        validation_text = tk.Text(
            validation_box, height=14, wrap="word", padx=7, pady=3,
            relief="flat", borderwidth=0, font=("Segoe UI", 9)
        )
        validation_text.pack(fill="x", expand=True)
        validation_text.insert("1.0", validation_display)
        validation_text.configure(state="disabled")

        reference_status = tk.StringVar(value="Reference status: checking…")
        ttk.Label(page_content, textvariable=reference_status, wraplength=1250).pack(
            anchor="w", padx=14, pady=(0, 8)
        )

        form = ttk.LabelFrame(page_content, text="Input variant features")
        form.pack(fill="x", padx=14, pady=3)

        # Pull coordinates from the main window as soon as the ML window opens.
        # add_manual() clears the start/end entry fields after storing the last
        # interval, so use highlight_interval as a fallback in that situation.
        try:
            initial_chrom = self.manual_vars["chrom"].get().strip() or "chr1"
            initial_start = self.manual_vars["start"].get().strip()
            initial_end = self.manual_vars["end"].get().strip()
        except Exception:
            initial_chrom, initial_start, initial_end = "chr1", "", ""
        saved_interval = self.last_manual_coordinate or self.highlight_interval
        if not initial_start and not initial_end and saved_interval:
            saved_chrom, saved_start, saved_end = saved_interval
            if not initial_chrom or norm_chr(initial_chrom) == norm_chr(saved_chrom):
                initial_chrom = saved_chrom
                initial_start = str(saved_start)
                initial_end = str(saved_end)

        variables = {}
        field_specs = [
            ("Chromosome", "Chromosome", initial_chrom),
            ("Start_0based", "Start (0-based)", initial_start),
            ("End_0based", "End (exclusive)", initial_end),
            ("Ref", "Reference allele (REF: A/C/G/T)", ""),
            ("Alt", "Alternate allele (ALT: A/C/G/T)", ""),
            ("Gene", "Gene annotation (GENCODE; TSS fallback)", "UNKNOWN"),
            ("PatientCount", "Count (descriptive lookup only; NOT an ML feature)", "UNKNOWN"),
            ("RBP_overlap", "Direct Common-RBP BED overlap", "UNKNOWN"),
            ("RegulomeDB_overlap", "Direct RegulomeDB BED overlap", "UNKNOWN"),
            ("TSS_overlap", "TSS overlap (auto-calculated YES/NO)", "UNKNOWN"),
            ("TSS_count", "TSS interval count (auto-calculated integer)", "UNKNOWN"),
            ("TSS_coordinates", "Overlapping TSS coordinates", "UNKNOWN")
        ]
        # Show REF/ALT input boxes only when the selected model uses them.
        # Otherwise keep hidden empty variables so the rest of the window works unchanged.
        field_specs = [spec for spec in field_specs if spec[0] not in {"Ref", "Alt"} or spec[0] in features]
        for allele_key in ("Ref", "Alt"):
            if allele_key not in features:
                variables[allele_key] = tk.StringVar(value="")
        # Keep 1-based position as an internally derived model feature, but do not show it.
        # It is computed automatically as Start_0based + 1 for BED coordinates.
        variables["Position_1based"] = tk.StringVar(value="")
        for i, (key, label, default) in enumerate(field_specs):
            row, col = divmod(i, 2)
            ttk.Label(form, text=label).grid(row=row*2, column=col, sticky="w", padx=8, pady=(6, 0))
            var = tk.StringVar(value=default)
            variables[key] = var
            if key in {"TSS_overlap", "TSS_count", "Gene", "PatientCount", "TSS_coordinates", "RBP_overlap", "RegulomeDB_overlap"}:
                widget = ttk.Entry(form, textvariable=var, width=42, state="readonly")
            else:
                widget = ttk.Entry(form, textvariable=var, width=30)
            widget.grid(row=row*2+1, column=col, sticky="ew", padx=8, pady=(1, 3))
        self._ml_coordinate_vars = variables
        form.columnconfigure(0, weight=1)
        form.columnconfigure(1, weight=1)

        output = tk.StringVar(value="Prediction: —")
        ttk.Label(page_content, textvariable=output, font=("Segoe UI", 10, "bold"),
                  wraplength=1120, justify="left").pack(fill="x", padx=14, pady=(2, 3))
        top5_var = tk.StringVar(value="Top 5: —")
        ttk.Label(page_content, textvariable=top5_var, font=("Segoe UI", 9, "bold"),
                  wraplength=1120, justify="left").pack(fill="x", padx=14, pady=(0, 3))
        probability_total = tk.StringVar(value="Sum of all class probabilities: —")
        ttk.Label(page_content, textvariable=probability_total, font=("Segoe UI", 10, "bold"),
                  wraplength=1120, justify="left").pack(fill="x", padx=14, pady=(0, 2))
        probability_box = ttk.LabelFrame(page_content, text="All cancer types — ranked probabilities (scroll independently)")
        probability_box.pack(fill="both", expand=True, padx=14, pady=(2, 6))
        probability_text_frame = ttk.Frame(probability_box)
        probability_text_frame.pack(fill="both", expand=True, padx=5, pady=5)
        probability_scroll = ttk.Scrollbar(probability_text_frame, orient="vertical")
        probability_scroll.pack(side="right", fill="y")
        probability_list = tk.Text(
            probability_text_frame, height=7, wrap="none",
            yscrollcommand=probability_scroll.set, font=("Consolas", 9),
            padx=6, pady=4
        )
        probability_list.pack(side="left", fill="both", expand=True)
        probability_scroll.configure(command=probability_list.yview)
        probability_list.insert("1.0", "Click Predict to calculate probabilities and display both probability and mutation-count rankings.")
        probability_list.configure(state="disabled")
        detail = tk.StringVar(value="")
        ttk.Label(page_content, textvariable=detail, wraplength=1120, justify="left").pack(fill="x", padx=14, pady=(0, 2))


        # Initial scroll region and wheel bindings scoped to this window.
        def cleanup_ml_window(event):
            if event.widget is not win:
                return
            page_canvas.unbind_all("<MouseWheel>")
            if getattr(self, "_ml_coordinate_vars", None) is variables:
                self._ml_coordinate_vars = None
            for main_key, trace_id in main_coordinate_trace_ids:
                try:
                    self.manual_vars[main_key].trace_remove("write", trace_id)
                except (KeyError, tk.TclError):
                    pass
        win.bind("<Destroy>", cleanup_ml_window, add="+")
        # Cache the TSS interval index so editing coordinates does not reread a large BED file.
        tss_index_cache = {"path": None, "mtime": None, "index": None}
        direct_index_cache = {
            "rbp": {"path": None, "mtime": None, "index": None},
            "reg": {"path": None, "mtime": None, "index": None},
        }
        tss_update_state = {"scheduled": False, "busy": False}
        gene_lookup_cache = {"path": None, "mtime": None, "variants": None}
        patient_count_lookup_state = {
            "value": None,
            "source": "dataset_median_display",
            "message": f"Count display: no exact master-variant match; dataset median={count_reference_display} (descriptive only, excluded from classifier).",
        }

        def fetch_patient_count_from_master_input():
            """Retrieve Count for an exact chromosome/start/end match in the master BED.

            A genomic coordinate can occur under more than one cancer type with
            different sample counts. Such cases are explicitly treated as
            ambiguous. Count is displayed for context only and is never a model feature.
            """
            chrom = variables["Chromosome"].get().strip()
            start_raw = variables["Start_0based"].get().strip()
            end_raw = variables["End_0based"].get().strip()
            if not chrom or not start_raw.isdigit() or not end_raw.isdigit():
                patient_count_lookup_state.update(
                    value=None, source="dataset_median_display",
                    message=f"Count lookup unavailable because coordinates are incomplete; dataset median {count_reference_display} shown for context only (not used by classifier)."
                )
                variables["PatientCount"].set("Enter valid coordinates")
                return None

            master_path = self.paths.get("mutations").get().strip() if self.paths.get("mutations") else ""
            if not master_path or not os.path.isfile(master_path):
                patient_count_lookup_state.update(
                    value=None, source="dataset_median_display",
                    message=f"Master BED unavailable; dataset median {count_reference_display} shown for context only (not used by classifier)."
                )
                variables["PatientCount"].set("Master BED unavailable; descriptive median shown")
                return None

            try:
                stat = os.stat(master_path)
                if (gene_lookup_cache["path"] != os.path.abspath(master_path)
                        or gene_lookup_cache["mtime"] != stat.st_mtime
                        or gene_lookup_cache["variants"] is None):
                    gene_lookup_cache.update(
                        path=os.path.abspath(master_path), mtime=stat.st_mtime,
                        variants=load_mutations(master_path)
                    )

                chrom_norm = norm_chr(chrom)
                start_i, end_i = int(start_raw), int(end_raw)
                matches = [
                    row for row in gene_lookup_cache["variants"]
                    if norm_chr(row.get("Chromosome", "")) == chrom_norm
                    and int(row.get("Start_0based", -1)) == start_i
                    and int(row.get("End_0based", -1)) == end_i
                ]

                count_by_label = []
                valid_counts = []
                for row in matches:
                    raw_count = row.get("Count", "")
                    try:
                        count_value = float(str(raw_count).replace(",", "").strip())
                    except (TypeError, ValueError):
                        continue
                    if not np.isfinite(count_value):
                        continue
                    valid_counts.append(count_value)
                    cancer_label = str(row.get("Cancer_type", "")).strip() or "Unspecified cancer type"
                    count_by_label.append((cancer_label, count_value))

                unique_counts = sorted(set(valid_counts))
                if not matches or not valid_counts:
                    patient_count_lookup_state.update(
                        value=None, source="dataset_median_display",
                        message=f"No exact master BED Count found; dataset median {count_reference_display} shown for context only (not used by classifier)."
                    )
                    variables["PatientCount"].set(
                        f"Not found; descriptive median {count_reference_display}"
                    )
                    return None

                if len(unique_counts) == 1:
                    observed_count = unique_counts[0]
                    patient_count_lookup_state.update(
                        value=observed_count, source="master_bed",
                        message=f"Count {observed_count:g} retrieved from exact master BED match for display only; it is not used by the classifier."
                    )
                    variables["PatientCount"].set(f"{observed_count:g} (master BED match)")
                    return observed_count

                # The same coordinate has cancer-specific rows with different Counts.
                # Keep observed counts visible; no Count value is passed to the classifier.
                detail_rows = list(dict.fromkeys(
                    f"{label}: {value:g}" for label, value in count_by_label
                ))
                detail_text = "; ".join(detail_rows[:3])
                if len(detail_rows) > 3:
                    detail_text += f"; +{len(detail_rows) - 3} more"
                patient_count_lookup_state.update(
                    value=None, source="dataset_median_display_ambiguous",
                    message=(f"Coordinate has multiple cancer-specific Counts ({detail_text}); "
                             f"dataset median {count_reference_display} shown for context only; Count is not used by classifier.")
                )
                variables["PatientCount"].set(
                    f"Ambiguous: {detail_text}; median {count_reference_display} shown for context"
                )
                return None
            except Exception as exc:
                patient_count_lookup_state.update(
                    value=None, source="dataset_median_display",
                    message=f"Master BED lookup failed ({exc}); dataset median {count_reference_display} shown for context only (not used by classifier)."
                )
                variables["PatientCount"].set("Lookup failed; descriptive median shown")
                return None

        # Prefer the GENCODE file already present on the user's PC. Only download if
        # no valid local GTF/GTF.GZ can be found.
        gencode_backend_path = CACHE_DIR / "gencode.v49.annotation.gtf.gz"

        def find_existing_gencode():
            candidates = []
            try:
                configured = _load_config().get("gencode_gtf", "")
                if configured:
                    candidates.append(Path(configured).expanduser())
            except Exception:
                pass

            home = Path.home()
            candidates.extend([
                REFERENCES_DIR / "gencode.v49.annotation.gtf",
                REFERENCES_DIR / "gencode.v49.annotation.gtf.gz",
                REFERENCES_DIR / "gencode.v48.annotation.gtf",
                REFERENCES_DIR / "gencode.v48.annotation.gtf.gz",
                DATA_DIR / "gencode.v49.annotation.gtf",
                DATA_DIR / "gencode.v49.annotation.gtf.gz",
                home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references" / "gencode.v49.annotation.gtf",
                home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references" / "gencode.v49.annotation.gtf.gz",
                home / "Desktop" / "genomic_annotation_project" / "references" / "gencode.v49.annotation.gtf",
                home / "Desktop" / "genomic_annotation_project" / "references" / "gencode.v49.annotation.gtf.gz",
                home / "Desktop" / "genomic-mutation-app" / "data" / "gencode.v49.annotation.gtf",
                home / "Desktop" / "genomic-mutation-app" / "data" / "gencode.v49.annotation.gtf.gz",
                home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references" / "gencode.v48.annotation.gtf",
                home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references" / "gencode.v48.annotation.gtf.gz",
                gencode_backend_path,
            ])
            seen = set()
            for candidate in candidates:
                try:
                    candidate = candidate.resolve()
                    if str(candidate).lower() in seen:
                        continue
                    seen.add(str(candidate).lower())
                    if candidate.is_file() and candidate.suffix.lower() in {".gtf", ".gz"}:
                        # Ignore empty/partial files. GTF annotation is normally much larger.
                        if candidate.stat().st_size > 100_000:
                            return candidate
                except Exception:
                    continue

            # Last local fallback: search common project/reference folders for a GENCODE GTF.
            search_roots = [
                REFERENCES_DIR,
                DATA_DIR,
                home / "Desktop" / "re_analysis" / "genomic_annotation_project" / "references",
                home / "Desktop" / "genomic_annotation_project" / "references",
                home / "Desktop" / "genomic-mutation-app" / "data",
                CACHE_DIR,
            ]
            for root in search_roots:
                try:
                    if not root.is_dir():
                        continue
                    for candidate in root.glob("gencode*.gtf*"):
                        if candidate.is_file() and candidate.stat().st_size > 100_000:
                            return candidate.resolve()
                except Exception:
                    continue
            return None

        local_gencode_path = find_existing_gencode()
        if local_gencode_path is not None:
            gtf_path_var = tk.StringVar(value=str(local_gencode_path))
        else:
            gtf_path_var = tk.StringVar(value=str(gencode_backend_path))
        gene_annotation_cache = {"path": None, "mtime": None, "records": None}
        gencode_download_state = {
            "started": False,
            "ready": bool(local_gencode_path or gencode_backend_path.is_file()),
            "using_local": bool(local_gencode_path and local_gencode_path != gencode_backend_path.resolve()),
        }

        def ensure_backend_gencode():
            current_gtf = Path(gtf_path_var.get()).expanduser()
            if current_gtf.is_file() or gencode_download_state["started"]:
                gencode_download_state["ready"] = current_gtf.is_file()
                return
            gencode_download_state["started"] = True
            def worker():
                try:
                    _download_to_cache(GENCODE_GTF_GRCH38, gencode_backend_path, timeout=180)
                    gencode_download_state["ready"] = True
                    gencode_download_state["using_local"] = False
                    def refresh_after_download():
                        gtf_path_var.set(str(gencode_backend_path))
                        gene_annotation_cache.update(path=None, mtime=None, records=None)
                        schedule_tss_update()
                    win.after(0, refresh_after_download)
                except Exception as exc:
                    gencode_download_state["started"] = False
                    def show_failure():
                        detail.set("GENCODE gene annotation could not be downloaded automatically. Check internet access and restart the app. " + str(exc))
                    try:
                        win.after(0, show_failure)
                    except Exception:
                        pass
            threading.Thread(target=worker, daemon=True).start()

        ensure_backend_gencode()

        def refresh_reference_status():
            active_gtf_path = Path(gtf_path_var.get()).expanduser()
            gtf_exists = active_gtf_path.is_file()
            gtf_downloading = gencode_download_state["started"] and not gtf_exists
            parts = []
            if gtf_exists and gencode_download_state.get("using_local", False):
                parts.append("GENCODE: found on this PC")
            elif gtf_exists:
                parts.append("GENCODE: cached in application backend")
            elif gtf_downloading:
                parts.append("GENCODE: downloading in background (no local file found)")
            else:
                parts.append("GENCODE: local file not found")
            for kind, label in (("rbp", "Common-RBP BED"), ("reg", "RegulomeDB BED"), ("tss", "TSS BED")):
                try:
                    pth = self.paths.get(kind).get().strip()
                except Exception:
                    pth = ""
                parts.append(f"{label}: {'ready' if pth and os.path.isfile(pth) else 'not configured/missing'}")
            reference_status.set("Reference status — " + " | ".join(parts))
            if not gtf_exists and not gencode_download_state["started"]:
                ensure_backend_gencode()
            if not gtf_exists or gencode_download_state["started"]:
                try:
                    win.after(1500, refresh_reference_status)
                except Exception:
                    pass

        refresh_reference_status()

        def parse_gtf_attributes(attr_text):
            attrs = {}
            for item in attr_text.strip().strip(";").split(";"):
                item = item.strip()
                if not item:
                    continue
                parts = item.split(None, 1)
                if len(parts) == 2:
                    attrs[parts[0]] = parts[1].strip().strip('"')
            return attrs

        def load_gene_annotation():
            path = gtf_path_var.get().strip()
            if not path or not os.path.isfile(path):
                return []
            stat = os.stat(path)
            if (gene_annotation_cache["path"] == os.path.abspath(path)
                    and gene_annotation_cache["mtime"] == stat.st_mtime
                    and gene_annotation_cache["records"] is not None):
                return gene_annotation_cache["records"]
            import gzip
            opener = gzip.open if path.lower().endswith(".gz") else open
            records = []
            with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9 or parts[2] not in {"gene", "transcript"}:
                        continue
                    try:
                        s1, e1 = int(parts[3]), int(parts[4])
                    except ValueError:
                        continue
                    attrs = parse_gtf_attributes(parts[8])
                    gene_name = attrs.get("gene_name", "")
                    gene_id = attrs.get("gene_id", "")
                    if not gene_name:
                        continue
                    strand = parts[6]
                    # GTF is 1-based inclusive; convert gene/transcript span to BED.
                    start0, end0 = s1 - 1, e1
                    tss0 = s1 - 1 if strand == "+" else e1 - 1
                    records.append({
                        "chrom": norm_chr(parts[0]), "start": start0, "end": end0,
                        "gene": gene_name, "gene_id": gene_id, "strand": strand,
                        "tss0": tss0, "feature": parts[2]
                    })
            gene_annotation_cache.update(path=os.path.abspath(path), mtime=stat.st_mtime, records=records)
            return records

        def _gene_symbols_from_tss_hits(hits):
            """Extract gene symbols from the extra columns of overlapping TSS BED rows.

            Supports rows such as: chrom, start, end, PLEKHG5, ENST... and
            a combined field such as "PLEKHG5 | ENST...". Transcript/gene IDs
            are deliberately not mistaken for gene symbols.
            """
            symbols = []
            label_pattern = re.compile(
                r"(?:gene_name|gene_symbol|gene)\s*[=: ]\s*[\"']?([A-Za-z0-9_.-]+)",
                flags=re.IGNORECASE,
            )
            for hit in hits:
                fields = hit.get("fields", [])[3:]
                for raw_field in fields:
                    text = str(raw_field).strip()
                    if not text:
                        continue
                    labeled = label_pattern.search(text)
                    pieces = [labeled.group(1)] if labeled else re.split(r"[|;,]", text)
                    for piece in pieces:
                        candidate = str(piece).strip().strip('\"\'[](){}')
                        if not candidate:
                            continue
                        candidate = candidate.split()[0].strip('\"\'[](){}:,')
                        upper = candidate.upper()
                        if (not candidate or upper in {".", "NA", "N/A", "NONE", "UNKNOWN", "TSS", "+", "-"}
                                or upper.startswith(("ENSG", "ENST", "ENSP", "TSS_", "TRANSCRIPT_"))):
                            continue
                        if "=" in candidate:
                            continue
                        if candidate not in symbols:
                            symbols.append(candidate)
            return symbols

        def fetch_gene_from_master_input():
            """Resolve a supporting gene label: GENCODE, overlapping TSS BED, then exact master record.

            Gene annotation is supplementary to cancer-type prediction. Failure to
            identify a gene must never prevent the classifier from running.
            """
            chrom = variables["Chromosome"].get().strip()
            start_raw = variables["Start_0based"].get().strip()
            end_raw = variables["End_0based"].get().strip()
            if not chrom or not start_raw.isdigit() or not end_raw.isdigit():
                variables["Gene"].set("UNKNOWN — gene annotation unavailable for incomplete coordinates")
                return
            try:
                start_i, end_i = int(start_raw), int(end_raw)
                chrom_norm = norm_chr(chrom)

                # First choice: GENCODE gene/transcript spans.
                records = load_gene_annotation()
                if records:
                    hits = [r for r in records if r["chrom"] == chrom_norm
                            and r["start"] < end_i and r["end"] > start_i]
                    gene_hits = [r for r in hits if r["feature"] == "gene"] or hits
                    genes = list(dict.fromkeys(r["gene"] for r in gene_hits if r["gene"]))
                    if genes:
                        variables["Gene"].set("; ".join(genes[:8]) + (f"; ... +{len(genes)-8}" if len(genes) > 8 else ""))
                        return

                # Second choice: overlapping records in the configured TSS BED.
                # calculate_tss_overlap() normally populates this cache; load it
                # here as well so this fallback works even if the UI update is pending.
                tss_index = tss_index_cache.get("index")
                if tss_index is None:
                    tss_path = ""
                    try:
                        if self.paths.get("tss"):
                            tss_path = self.paths["tss"].get().strip()
                    except Exception:
                        pass
                    if not tss_path:
                        try:
                            tss_path = _load_config().get("tss", "")
                        except Exception:
                            pass
                    if tss_path and os.path.isfile(tss_path):
                        stat = os.stat(tss_path)
                        if (tss_index_cache["path"] != os.path.abspath(tss_path)
                                or tss_index_cache["mtime"] != stat.st_mtime
                                or tss_index_cache["index"] is None):
                            tss_rows = read_bed(tss_path)
                            tss_index_cache.update(
                                path=os.path.abspath(tss_path), mtime=stat.st_mtime,
                                index=IntervalIndex(tss_rows) if tss_rows else None,
                            )
                        tss_index = tss_index_cache.get("index")
                if tss_index is not None:
                    tss_hits = tss_index.find(chrom_norm, start_i, end_i)
                    tss_genes = _gene_symbols_from_tss_hits(tss_hits)
                    if tss_genes:
                        display = "; ".join(tss_genes[:8])
                        if len(tss_genes) > 8:
                            display += f"; ... +{len(tss_genes)-8}"
                        variables["Gene"].set(display + " (from overlapping TSS BED)")
                        return

                # Last choice: exact interval in the master candidate list / training data.
                master_path = self.paths.get("mutations").get().strip() if self.paths.get("mutations") else ""
                candidates = []
                if master_path and os.path.isfile(master_path):
                    stat = os.stat(master_path)
                    if (gene_lookup_cache["path"] != os.path.abspath(master_path) or
                            gene_lookup_cache["mtime"] != stat.st_mtime or
                            gene_lookup_cache["variants"] is None):
                        gene_lookup_cache.update(path=os.path.abspath(master_path), mtime=stat.st_mtime,
                                                 variants=load_mutations(master_path))
                    candidates = gene_lookup_cache["variants"]
                else:
                    for _, row in data.iterrows():
                        try:
                            candidates.append({"Chromosome": norm_chr(row.get("Chromosome", "")),
                                               "Start_0based": int(row.get("Start_0based")),
                                               "End_0based": int(row.get("End_0based")),
                                               "Gene": str(row.get("Gene", "")).strip()})
                        except (TypeError, ValueError):
                            continue
                matches = [m for m in candidates
                           if norm_chr(m.get("Chromosome", "")) == chrom_norm
                           and int(m.get("Start_0based", -1)) == start_i
                           and int(m.get("End_0based", -1)) == end_i
                           and str(m.get("Gene", "")).strip()
                           and str(m.get("Gene", "")).strip().lower() not in {"nan", "none"}]
                genes = list(dict.fromkeys(str(m["Gene"]).strip() for m in matches))
                variables["Gene"].set("; ".join(genes) if genes else "UNKNOWN — gene annotation unavailable (prediction can still proceed)")
            except Exception as exc:
                variables["Gene"].set(f"UNKNOWN — gene lookup unavailable ({type(exc).__name__})")

        def get_direct_index(kind):
            """Load/cache the configured RBP or RegulomeDB BED interval index."""
            cache = direct_index_cache[kind]
            try:
                path = self.paths.get(kind).get().strip()
            except Exception:
                path = ""
            if not path or not os.path.isfile(path):
                cache.update({"path": None, "mtime": None, "index": None})
                return None
            try:
                mtime = os.path.getmtime(path)
                if cache["path"] != path or cache["mtime"] != mtime or cache["index"] is None:
                    cache["index"] = IntervalIndex(read_bed(path))
                    cache["path"] = path
                    cache["mtime"] = mtime
                return cache["index"]
            except Exception:
                return None

        def calculate_direct_overlaps(chrom, start, end):
            """Report direct BED overlaps separately from the ML estimate."""
            results = {}
            for kind, field in (("rbp", "RBP_overlap"), ("reg", "RegulomeDB_overlap")):
                index = get_direct_index(kind)
                if index is None:
                    variables[field].set("UNKNOWN — configure BED")
                    results[kind] = None
                    continue
                hits = index.find(chrom, start, end)
                variables[field].set("YES" if hits else "NO")
                results[kind] = hits
            return results

        def calculate_tss_overlap():
            """Automatically resolve TSS overlap using the configured local TSS BED/TSV.

            The reference must use the same genome build and 0-based, half-open coordinates
            as the variant inputs. If no usable reference is configured, report UNKNOWN.
            """
            if tss_update_state["busy"]:
                return False
            tss_update_state["busy"] = True
            try:
                chrom = variables["Chromosome"].get().strip()
                start_raw = variables["Start_0based"].get().strip()
                end_raw = variables["End_0based"].get().strip()
                pos_raw = variables["Position_1based"].get().strip()
                if not start_raw and pos_raw.isdigit():
                    start_raw = str(int(pos_raw) - 1)
                    variables["Start_0based"].set(start_raw)
                if start_raw and not end_raw and start_raw.isdigit():
                    end_raw = str(int(start_raw) + 1)
                    variables["End_0based"].set(end_raw)
                if start_raw.isdigit() and not pos_raw:
                    variables["Position_1based"].set(str(int(start_raw) + 1))

                tss_path = ""
                try:
                    if self.paths.get("tss"):
                        tss_path = self.paths["tss"].get().strip()
                except Exception:
                    pass
                if not tss_path:
                    try:
                        tss_path = _load_config().get("tss", "")
                    except Exception:
                        tss_path = ""

                if (not chrom or not start_raw or not end_raw or
                        not start_raw.isdigit() or not end_raw.isdigit() or
                        not tss_path or not os.path.isfile(tss_path)):
                    variables["TSS_overlap"].set("UNKNOWN")
                    variables["TSS_count"].set("UNKNOWN")
                    variables["TSS_coordinates"].set("UNKNOWN")
                    return False

                stat = os.stat(tss_path)
                if (tss_index_cache["path"] != os.path.abspath(tss_path) or
                        tss_index_cache["mtime"] != stat.st_mtime or
                        tss_index_cache["index"] is None):
                    rows = read_bed(tss_path)
                    if not rows:
                        tss_index_cache.update(path=None, mtime=None, index=None)
                        variables["TSS_overlap"].set("UNKNOWN")
                        variables["TSS_count"].set("UNKNOWN")
                        variables["TSS_coordinates"].set("UNKNOWN")
                        return False
                    tss_index_cache.update(path=os.path.abspath(tss_path),
                                           mtime=stat.st_mtime,
                                           index=IntervalIndex(rows))

                hits = tss_index_cache["index"].find(chrom, int(start_raw), int(end_raw))
                variables["TSS_overlap"].set("YES" if hits else "NO")
                variables["TSS_count"].set(str(len(hits)))
                if hits:
                    labels = []
                    for row in hits[:8]:
                        extra = " | ".join(row["fields"][3:]) if len(row["fields"]) > 3 else ""
                        labels.append(f'{row["chrom"]}:{row["start"]}-{row["end"]}' + (f" ({extra})" if extra else ""))
                    if len(hits) > 8:
                        labels.append(f"... and {len(hits)-8} more intervals")
                    variables["TSS_coordinates"].set("; ".join(labels))
                else:
                    variables["TSS_coordinates"].set("None")
                return True
            except Exception:
                variables["TSS_overlap"].set("UNKNOWN")
                variables["TSS_count"].set("UNKNOWN")
                return False
            finally:
                tss_update_state["busy"] = False

        def schedule_tss_update(*_):
            """Recalculate automatically after chromosome/coordinate edits."""
            if tss_update_state["scheduled"]:
                return
            tss_update_state["scheduled"] = True
            def run_update():
                tss_update_state["scheduled"] = False
                try:
                    chrom = variables["Chromosome"].get().strip()
                    start_raw = variables["Start_0based"].get().strip()
                    end_raw = variables["End_0based"].get().strip()
                    if chrom and start_raw and end_raw:
                        start, end = int(float(start_raw)), int(float(end_raw))
                        if start >= 0 and end > start:
                            calculate_direct_overlaps(chrom, start, end)
                        else:
                            for field in ("RBP_overlap", "RegulomeDB_overlap"):
                                variables[field].set("UNKNOWN — invalid interval")
                    else:
                        for field in ("RBP_overlap", "RegulomeDB_overlap"):
                            variables[field].set("UNKNOWN — enter coordinates")
                except Exception:
                    for field in ("RBP_overlap", "RegulomeDB_overlap"):
                        variables[field].set("UNKNOWN — enter valid coordinates")
                calculate_tss_overlap()
                fetch_gene_from_master_input()
                fetch_patient_count_from_master_input()
            win.after_idle(run_update)

        for coordinate_key in ("Chromosome", "Start_0based", "End_0based", "Position_1based"):
            variables[coordinate_key].trace_add("write", schedule_tss_update)

        # Keep the ML coordinate form synchronized with the main-window inputs.
        # The sync is one-way (main GUI -> ML form) to avoid trace recursion.
        def sync_main_coordinates_to_ml(*_):
            try:
                main_chrom = self.manual_vars["chrom"].get().strip() or "chr1"
                main_start = self.manual_vars["start"].get().strip()
                main_end = self.manual_vars["end"].get().strip()

                # Prefer the visible fields. If they are blank after an older
                # workflow/session, recover the persistent last-added coordinate.
                saved_interval = self.last_manual_coordinate or self.highlight_interval
                if not main_start and not main_end and saved_interval:
                    saved_chrom, saved_start, saved_end = saved_interval
                    if norm_chr(main_chrom) == norm_chr(saved_chrom):
                        main_chrom = saved_chrom
                        main_start = str(saved_start)
                        main_end = str(saved_end)

                if variables["Chromosome"].get() != main_chrom:
                    variables["Chromosome"].set(main_chrom)
                if variables["Start_0based"].get() != main_start:
                    variables["Start_0based"].set(main_start)
                if variables["End_0based"].get() != main_end:
                    variables["End_0based"].set(main_end)
            except (KeyError, tk.TclError):
                # The ML window may be closing while the main entry changes.
                return

        main_coordinate_trace_ids = []
        for main_key in ("chrom", "start", "end"):
            try:
                trace_id = self.manual_vars[main_key].trace_add(
                    "write", sync_main_coordinates_to_ml
                )
                main_coordinate_trace_ids.append((main_key, trace_id))
            except (KeyError, tk.TclError):
                pass

        # Populate annotation fields once at startup, and keep them refreshed
        # after any subsequent coordinate synchronization/edit.
        win.after_idle(sync_main_coordinates_to_ml)
        win.after_idle(schedule_tss_update)

        def make_input():
            chrom = norm_chr(variables["Chromosome"].get().strip())
            start_raw = variables["Start_0based"].get().strip()
            end_raw = variables["End_0based"].get().strip()
            start_value, end_value = int(start_raw), int(end_raw)
            gene_display = variables["Gene"].get().strip()
            gene_value = gene_display.split(";")[0].strip()
            if not gene_value or gene_value.upper().startswith("UNKNOWN"):
                # Gene is a supporting categorical feature, not a prediction prerequisite.
                # The fitted OneHotEncoder ignores this unseen category safely.
                gene_value = "UNKNOWN"
            elif ";" in gene_display:
                # Avoid selecting one gene arbitrarily when a region overlaps multiple genes.
                gene_value = "MULTIPLE_GENES"
            # Remove the TSS provenance suffix from a single resolved gene label.
            gene_value = re.sub(r"\s*\(from overlapping TSS BED\)$", "", gene_value, flags=re.IGNORECASE).strip()

            rbp_index = get_direct_index("rbp")
            regulome_index = get_direct_index("reg")
            if rbp_index is None or regulome_index is None:
                raise ValueError("Configure valid Common-RBP and RegulomeDB BED files before prediction.")
            rbp_hits = rbp_index.find(chrom, start_value, end_value)
            regulome_hits = regulome_index.find(chrom, start_value, end_value)

            ref_value = variables["Ref"].get().strip().upper()
            alt_value = variables["Alt"].get().strip().upper()
            if ref_value not in {"A", "C", "G", "T"}:
                ref_value = np.nan
            if alt_value not in {"A", "C", "G", "T"}:
                alt_value = np.nan

            row = {
                "Chromosome": chrom,
                "Gene": gene_value,
                "Start_0based": float(start_value),
                "Ref": ref_value,
                "Alt": alt_value,
                "RBP_overlap_ml": 1 if rbp_hits else 0,
                "RBP_site_count": float(min(len(rbp_hits), 10) + (1 if len(rbp_hits) > 10 else 0)),
                "RegulomeDB_overlap_ml": 1 if regulome_hits else 0,
                "RegulomeDB_site_count": float(min(len(regulome_hits), 10) + (1 if len(regulome_hits) > 10 else 0)),
                "TSS_overlap_ml": 1 if variables["TSS_overlap"].get().strip().upper() == "YES" else 0,
                "TSS_count": float(variables["TSS_count"].get()) if variables["TSS_count"].get().strip().isdigit() else 0.0,
            }
            return pd.DataFrame([row], columns=features)

        def predict_now():
            # Clear prior results before validating the new coordinate so an error
            # cannot leave an old cancer-type prediction visible as though it were current.
            output.set("Prediction: calculating…")
            top5_var.set("Top 5: calculating…")
            probability_total.set("Sum of all class probabilities: —")
            detail.set("")
            probability_list.configure(state="normal")
            probability_list.delete("1.0", "end")
            probability_list.insert("1.0", "Calculating cancer-type probabilities for the current coordinates…")
            probability_list.configure(state="disabled")
            try:
                chrom = variables["Chromosome"].get().strip()
                start_raw = variables["Start_0based"].get().strip()
                end_raw = variables["End_0based"].get().strip()
                if not chrom or not start_raw or not end_raw:
                    raise ValueError("Enter chromosome, 0-based start, and end-exclusive coordinates.")
                start, end = int(start_raw), int(end_raw)
                if start < 0 or end <= start:
                    raise ValueError("Coordinates must have start >= 0 and end > start.")
                calculate_direct_overlaps(chrom, start, end)
                calculate_tss_overlap()
                fetch_gene_from_master_input()
                fetch_patient_count_from_master_input()
                for allele_feature in ("Ref", "Alt"):
                    if allele_feature in features:
                        allele_value = variables[allele_feature].get().strip().upper()
                        if allele_value not in {"A", "C", "G", "T"}:
                            label = "reference (REF)" if allele_feature == "Ref" else "alternate (ALT)"
                            raise ValueError(
                                f"The selected model uses the {label} feature. Enter one nucleotide: A, C, G, or T."
                            )
                sample = make_input()
                predicted = str(model.predict(sample)[0])
                probabilities = model.predict_proba(sample)[0]
                ranked = sorted(zip(model_classes, probabilities), key=lambda pair: pair[1], reverse=True)
                probability_sum = float(sum(float(p) for _, p in ranked))
                if not np.isfinite(probability_sum) or probability_sum <= 0:
                    raise ValueError("The model returned invalid class probabilities.")
                ranked = [(label, float(prob) / probability_sum) for label, prob in ranked]

                top5_lines = [
                    f"{i}) {label} ({prob:.2%})"
                    for i, (label, prob) in enumerate(ranked[:5], start=1)
                ]
                top5_var.set("Top 5: " + "  |  ".join(top5_lines))
                probability_total.set(
                    f"Sum of all {len(ranked)} class probabilities: "
                    f"{sum(prob for _, prob in ranked) * 100:.2f}%"
                )

                bar_width = 30
                rows = [
                    "PROBABILITY RANKING (model prediction)",
                    "Rank  Probability  Cancer type",
                ]
                for i, (label, prob) in enumerate(ranked, start=1):
                    filled = min(bar_width, int(round(prob * bar_width)))
                    bar = "█" * filled + "░" * (bar_width - filled)
                    rows.append(f"{i:>2}.   {prob:>7.2%}  {bar}  {label}")

                count_ranked = sorted(
                    ((label, float(cancer_mutation_totals.get(label, 0.0))) for label in model_classes),
                    key=lambda pair: pair[1], reverse=True
                )
                rows.extend([
                    "",
                    "MUTATION-COUNT RANKING (unique genomic variants per cancer type)",
                    "Rank  Unique mutations  Cancer type",
                ])
                for i, (label, total_count) in enumerate(count_ranked, start=1):
                    rows.append(f"{i:>2}.   {total_count:>16,.0f}  {label}")
                probability_list.configure(state="normal")
                probability_list.delete("1.0", "end")
                probability_list.insert("1.0", "\n".join(rows))
                probability_list.configure(state="disabled")

                output.set(f"Predicted cancer type: {predicted}")
                detail.set(
                    "The probabilities are model estimates, not calibrated clinical probabilities. "
                    + patient_count_lookup_state["message"] + " "
                    + "The second ranking is descriptive: it orders cancer types by the number of unique genomic variant "
                    "coordinates (chromosome + start + end), counting each coordinate once per cancer type; "
                    "it is not a second model prediction. Count/PatientCount is descriptive metadata only and is excluded from all classifier features. "
                    "The primary displayed model evaluation uses 10-fold StratifiedGroupKFold grouped by genomic coordinate, so the same variant position is never present in both training and validation within a fold; other variants in the same gene can be. Gene-grouped CV (unseen genes) is reported as a secondary scope check; the classifier is intended for genes represented in the training data. Independent external validation is still required."
                )
            except Exception as e:
                output.set("Prediction not completed")
                top5_var.set("Top 5: unavailable")
                probability_total.set("Sum of all class probabilities: —")
                probability_list.configure(state="normal")
                probability_list.delete("1.0", "end")
                probability_list.insert("1.0", f"Prediction was not completed.\n{e}")
                probability_list.configure(state="disabled")
                messagebox.showerror("Prediction error", f"Check coordinates and required reference files, then try again.\n\n{e}", parent=win)

        predict_button = ttk.Button(buttons, text="Predict", command=predict_now)
        predict_button.pack(side="left", padx=(0, 8))
        predict_button.configure(width=14)
        ttk.Button(
            buttons, text="Sync coordinates from main window",
            command=lambda: (sync_main_coordinates_to_ml(), schedule_tss_update())
        ).pack(side="left", padx=(0, 8))

        def export_cv_metrics():
            if "Accuracy" not in cv_metrics:
                messagebox.showwarning(
                    "Validation unavailable",
                    "Cross-validation metrics were not computed. Check the validation message before exporting.",
                    parent=win
                )
                return
            path = filedialog.asksaveasfilename(
                parent=win, title="Export cross-validation metrics",
                defaultextension=".csv", initialfile="cancer_type_model_cv_metrics.csv",
                filetypes=[("CSV files", "*.csv")]
            )
            if not path:
                return
            try:
                pd.DataFrame(comparison_rows).to_csv(path, index=False)
                messagebox.showinfo("Export complete", f"Validation metrics saved to:\n{path}", parent=win)
            except Exception as exc:
                messagebox.showerror("Export failed", str(exc), parent=win)

        ttk.Button(buttons, text="Export CV metrics CSV", command=export_cv_metrics).pack(side="left", padx=(0, 8))

        def export_oof_probabilities():
            """Export selected model's pooled out-of-fold class probabilities."""
            if primary_oof_probabilities is None or len(primary_oof_probabilities) != len(y):
                messagebox.showwarning(
                    "OOF probabilities unavailable",
                    "Out-of-fold probabilities were not computed for the selected model.",
                    parent=win
                )
                return
            path = filedialog.asksaveasfilename(
                parent=win, title="Export OOF prediction probabilities",
                defaultextension=".csv",
                initialfile="cancer_type_oof_probabilities.csv",
                filetypes=[("CSV files", "*.csv")]
            )
            if not path:
                return
            try:
                probability_frame = pd.DataFrame(
                    primary_oof_probabilities,
                    columns=[f"Probability: {label}" for label in classes]
                )
                probability_frame.insert(0, "predicted_label", primary_oof_predictions)
                probability_frame.insert(0, "true_label", y.astype(str).to_numpy())
                probability_frame.insert(0, "record_index", np.arange(len(y)))
                probability_frame["feature_configuration"] = primary_name
                probability_frame["validation"] = "10-fold StratifiedGroupKFold by Coordinate (Gradient Boosting) pooled OOF"
                probability_frame.to_csv(path, index=False, encoding="utf-8-sig")
                messagebox.showinfo(
                    "Export complete",
                    "Pooled out-of-fold class probabilities saved to:\n" + path +
                    "\n\nEach probability column corresponds to a cancer type. "
                    "Rows are in the same order as the evaluated records.",
                    parent=win
                )
            except Exception as exc:
                messagebox.showerror("Export failed", str(exc), parent=win)

        ttk.Button(
            buttons, text="Export OOF ROC Probabilities CSV", command=export_oof_probabilities
        ).pack(side="left", padx=(0, 8))

        def export_fold_metrics():
            if not fold_metric_rows:
                messagebox.showwarning("Fold metrics unavailable", "No per-fold metrics were computed.", parent=win)
                return
            path = filedialog.asksaveasfilename(
                parent=win, title="Export per-fold metrics",
                defaultextension=".csv", initialfile="cancer_type_per_fold_metrics.csv",
                filetypes=[("CSV files", "*.csv")]
            )
            if not path:
                return
            try:
                pd.DataFrame(fold_metric_rows).to_csv(path, index=False, encoding="utf-8-sig")
                messagebox.showinfo("Export complete", f"Per-fold metrics saved to:\n{path}", parent=win)
            except Exception as exc:
                messagebox.showerror("Export failed", str(exc), parent=win)

        ttk.Button(buttons, text="Export per-fold metrics CSV", command=export_fold_metrics).pack(side="left", padx=(0, 8))

        def export_per_class_recall():
            """Export per-class recall/support from the selected model's pooled OOF predictions."""
            if not per_class_recall_rows:
                messagebox.showwarning(
                    "Evaluation unavailable", "Per-class recall has not been computed.", parent=win
                )
                return
            path = filedialog.asksaveasfilename(
                parent=win, title="Export per-class recall",
                defaultextension=".csv", initialfile="cancer_type_per_class_report.csv",
                filetypes=[("CSV files", "*.csv")]
            )
            if not path:
                return
            try:
                pd.DataFrame(per_class_recall_rows).to_csv(path, index=False, encoding="utf-8-sig")
                messagebox.showinfo(
                    "Export complete",
                    "Per-class precision, recall, F1, support, and predicted counts saved to:\n" + path,
                    parent=win
                )
            except Exception as exc:
                messagebox.showerror("Export failed", str(exc), parent=win)

        ttk.Button(
            buttons, text="Export per-class report CSV", command=export_per_class_recall
        ).pack(side="left", padx=(0, 8))

        def export_confusion_matrix():
            """Export a labelled confusion matrix: true classes by predicted classes."""
            if confusion_matrix_frame is None or confusion_matrix_frame.empty:
                messagebox.showwarning(
                    "Evaluation unavailable", "The confusion matrix has not been computed.", parent=win
                )
                return
            path = filedialog.asksaveasfilename(
                parent=win, title="Export coordinate-grouped confusion matrix",
                defaultextension=".csv", initialfile="cancer_type_coordinate_grouped_confusion_matrix.csv",
                filetypes=[("CSV files", "*.csv")]
            )
            if not path:
                return
            try:
                confusion_matrix_frame.to_csv(path, encoding="utf-8-sig")
                messagebox.showinfo(
                    "Export complete",
                    "Coordinate-grouped confusion matrix saved to:\n" + path +
                    "\n\nRows = true cancer types; columns = predicted cancer types.",
                    parent=win
                )
            except Exception as exc:
                messagebox.showerror("Export failed", str(exc), parent=win)

        ttk.Button(
            buttons, text="Export Coordinate-Grouped Confusion Matrix CSV", command=export_confusion_matrix
        ).pack(side="left", padx=(0, 8))

        def export_mutation_coverage():
            """Export descriptive mutation overlap/coverage, separate from ML accuracy."""
            try:
                required_cols = [
                    "Chromosome", "Start_0based", "End_0based", "Cancer_type",
                    "Common_RBP_overlap", "RegulomeDB_overlap"
                ]
                missing_cols = [c for c in required_cols if c not in coverage_data.columns]
                if missing_cols:
                    raise ValueError("Coverage export is missing columns: " + ", ".join(missing_cols))

                cov = coverage_data.copy()
                cov["Chromosome"] = cov["Chromosome"].astype(str).map(norm_chr)
                cov["Start_0based"] = pd.to_numeric(cov["Start_0based"], errors="coerce")
                cov["End_0based"] = pd.to_numeric(cov["End_0based"], errors="coerce")
                cov = cov.dropna(subset=["Start_0based", "End_0based"])
                cov["_coord"] = (
                    cov["Chromosome"] + ":" + cov["Start_0based"].astype(int).astype(str)
                    + "-" + cov["End_0based"].astype(int).astype(str)
                )
                # One coordinate may have multiple cancer labels. Count it once overall,
                # but allow it in each source cancer-type stratum where it is labelled.
                cov["RBP_yes"] = cov["Common_RBP_overlap"].eq("YES")
                cov["REG_yes"] = cov["RegulomeDB_overlap"].eq("YES")
                cov["Both_yes"] = cov["RBP_yes"] & cov["REG_yes"]
                cov["Either_yes"] = cov["RBP_yes"] | cov["REG_yes"]

                rows = []
                def add_summary(scope, frame):
                    # collapse duplicate records per coordinate for coverage denominators
                    one = frame.sort_values("_coord").drop_duplicates("_coord")
                    n = len(one)
                    rbp_n = int(one["RBP_yes"].sum())
                    reg_n = int(one["REG_yes"].sum())
                    both_n = int(one["Both_yes"].sum())
                    either_n = int(one["Either_yes"].sum())
                    rows.append({
                        "scope": scope, "records": len(frame), "unique_coordinates": n,
                        "RBP_overlapping_unique": rbp_n,
                        "RBP_coverage_pct": round(100 * rbp_n / n, 4) if n else 0,
                        "RegulomeDB_overlapping_unique": reg_n,
                        "RegulomeDB_coverage_pct": round(100 * reg_n / n, 4) if n else 0,
                        "both_unique": both_n,
                        "both_pct": round(100 * both_n / n, 4) if n else 0,
                        "either_unique": either_n,
                        "either_pct": round(100 * either_n / n, 4) if n else 0,
                        "neither_unique": n - either_n,
                        "neither_pct": round(100 * (n - either_n) / n, 4) if n else 0,
                    })

                add_summary("ALL_ELIGIBLE_LABELLED_RECORDS", cov)
                for cancer, frame in cov.groupby("Cancer_type", dropna=False):
                    add_summary(str(cancer), frame)

                path = filedialog.asksaveasfilename(
                    parent=win, title="Export mutation overlap and coverage",
                    defaultextension=".csv", initialfile="mutation_coverage_summary.csv",
                    filetypes=[("CSV files", "*.csv")]
                )
                if not path:
                    return
                pd.DataFrame(rows).to_csv(path, index=False)
                messagebox.showinfo(
                    "Coverage export complete",
                    "Saved descriptive mutation overlap/coverage (not classification accuracy) to:\n" + path,
                    parent=win
                )
            except Exception as exc:
                messagebox.showerror("Coverage export failed", str(exc), parent=win)

        ttk.Button(buttons, text="Export mutation coverage CSV", command=export_mutation_coverage).pack(side="left", padx=(0, 8))

        def clear_inputs():
            for key, var in variables.items():
                if key in {"TSS_overlap", "TSS_count", "Gene", "TSS_coordinates", "RBP_overlap", "RegulomeDB_overlap"}:
                    var.set("UNKNOWN")
                elif key in {"Ref", "Alt"}:
                    var.set("")
                elif key == "Chromosome":
                    var.set("chr1")
                else:
                    var.set("")
            output.set("Enter coordinates, then click Predict.")
            detail.set("")

        ttk.Button(buttons, text="Clear", command=clear_inputs).pack(side="left")


    def export_results(self):
        self.save_csv(
            self.results, "genomic_mutation_annotations.csv"
        )



if __name__ == "__main__":
    try:
        app = MutationApp()
        app.mainloop()
    except ImportError:
        root = tk.Tk()
        root.withdraw()
        messagebox.showerror(
            "Missing package",
            "Install SciPy using:\npython -m pip install scipy"
        )
        root.destroy()
