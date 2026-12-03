"""Claim 3 on one simulated triplet (plan, sections 3 and 12; notes/benchmark/PROTOCOL.md, section 9.3): each entrant's
response to a change of propensity (R_P) and to a change of sampling (R_B).

A triplet is three members from one seed (benchmark/sims/): base; changed (the progenitors' propensity for fate 0
shifted); thinned (the base propensity, observed at the changed member's numbers: realised per sample, label and
progress bin in Wright-Fisher and the diffusion, expected per depth and fate in LineageSim; benchmark/sims/population.py).
The members share their structure, so a progenitor is the same cell in all three, identified by its day, clone and
genealogy (truth.npz: slot_day, slot_clone, slot_path; LineageSim: depth and node). The progenitors are the base
member's early cells without an end label, present in all three members: the thinned member keeps exactly these cells
(in the changed member some of them may have reached an end state). With x the true probability of fate 0
(truth.npz, p_true) and p an entrant's share for it, over the progenitors the entrant covered in all three members (plan, section 33):
  R_P = mean(p_changed - p_base) / mean(x_changed - x_base)
  R_B = mean(p_thinned - p_base) / mean(x_changed - x_base)     (the thinned member's own true change is 0)
  R_S = R_P - R_B
the three means over the same cells; a seed is evaluated for the entrant when those cells are at least half of the
progenitors (benchmark/stagec/dev_triplets.py), and a zero denominator leaves R_P and R_B undefined.
Each side's run follows rule 1 as correction C8 reads it (correction C14, ruling R5 of 2026-11-29: one rule 1
everywhere): the confirmation scorer's score.shares_at, which takes the remedied run only where the tool's own check
stopped the default with the message that names the remedy, or where Palantir's default finished without an estimate
for an end (rule 3); the rows read under deviation 7; a record not yet a result refused (finding F1). It replaced
benchmark/stageb/score_perturbed.entrant_run, which took the remedy after any stop. A triplet whose members ran under
different procedures of it is flagged (mixed_rule1). Beside the entrants, three references: the state-only transfer
reference (k-nearest neighbours, k = 15, on the base member's expression, trained on the base member's scored cells
and their clone readout, applied to every member's progenitors); the reader of the truth (ridge on the base member's
progenitors' expression against their true probability, the penalty by cross-validation, applied to every member's
progenitors); and the reference trained on each member's own clones (the same regression as the first, trained on
that member's scored cells, cross-fitted by clone where it predicts its own training cells). The first two read the
members' expression over the base member's variable genes by name (aligned_features). For each entrant, the base
member's level beside: the correlation of its shares with the truth and its mean share per fate. Runs: results/benchmark/stagec/sims_runs/<member>/ (benchmark/stagec/draws_sims.sh).
Writes results/benchmark/stagec/triplets/<base member>.json and prints a table (--runs and --out name other folders
for the runs and the scores: the development triplets, benchmark/stagec/dev_triplets.sh).
Usage  env/matrix/bin/python -I benchmark/stagec/score_triplet.py <base folder> <changed folder> <thinned folder>
         [--runs DIR] [--out DIR]
"""
import csv
import json
import os
import sys

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import truth as T  # noqa: E402
import score as SC  # noqa: E402  (rule 1 as C8 reads it: shares_at; correction C14)

# Claim 3's entrants (the snapshot entrants other than Slingshot), then the time tier and the floors beside them.
TOOLS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'moscot', 'wot',
         'floor_absorption', 'floor_centroid')
FATE = 0
RUNS = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'sims_runs')     # --runs DIR: the runs' folder
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'triplets')       # --out DIR: where the scores go


class Member:
    def __init__(self, folder):
        self.folder, self.name = folder, os.path.basename(os.path.normpath(folder))
        self.z = np.load(os.path.join(folder, 'truth.npz'), allow_pickle=False)
        with open(os.path.join(folder, 'manifest.json')) as fh:
            self.man = json.load(fh)
        with open(os.path.join(folder, 'obs.csv'), newline='') as fh:
            self.end = np.array([r['end'] for r in csv.DictReader(fh)])
        self.n = len(self.end)
        self.ends = list(self.man['ends'])
        early = int(self.man['early_days'][0])
        if 'slot_node' in self.z.files:      # LineageSim: a cell is a node of the one tree its members share (day = depth)
            ids = zip(self.z['slot_depth'], self.z['slot_node'])
        else:                                # ours: a cell is its day, clone and genealogy (benchmark/sims/population.py)
            ids = zip(self.z['slot_day'], self.z['slot_clone'], self.z['slot_path'])
        self.key = {tuple(int(v) for v in k): i for i, k in enumerate(ids)}
        self.early = [k for k, i in self.key.items() if k[0] == early and self.end[i] == '']
        self.X = sp.load_npz(os.path.join(folder, 'X_hvg_log1p.npz')).toarray().astype(float)
        gfile = os.path.join(folder, 'genes_hvg.txt')
        self.genes = [g.strip() for g in open(gfile)] if os.path.exists(gfile) else None

    def all_counts(self):
        """Every gene's stored values and names (source.h5ad)."""
        import anndata as ad
        a = ad.read_h5ad(os.path.join(self.folder, 'source.h5ad'))
        return sp.csr_matrix(a.X), list(a.var_names)

    def shares(self, tool, rows):
        base = os.path.join(RUNS, self.name)
        # K4 (the coordinating session, 2026-11-30): claim 3's seven are every triplet's entrants (sims.sh's TOOLS7),
        # so an absent run of one is not made (NotAResultYet), never rule 2's; the time tier and the floors beside
        # are read as before (sims.sh names the time tier on its beside seeds only: score.sims_runs_not_made counts it)
        SC.absent(base, tool, frozenset(SC.CLAIM23))
        if not os.path.isdir(base):
            return None, 'no runs'
        # rule 1 as correction C8 reads it (correction C14): score.shares_at, whether a remedy follows asked of the
        # default's rows as stored and the estimates read under deviation 7, a record not yet a result refused (F1);
        # the rows given in the member's own numbering, passed in its file numbering (Snapshot's full_cell)
        rows = np.asarray(rows, int)
        ch = SC.shares_at(self.folder, base, tool, SC.Snapshot(self.folder).full_cell[rows], self.ends)
        if ch['P'] is None:
            return None, ch['verdict']
        P = np.full((self.n, len(self.ends)), np.nan)
        P[rows] = ch['P']
        return P, ch['run']


def knn_predict(Xtr, ytr, Xte, k=15):
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=min(k, len(Xtr))).fit(Xtr)
    return ytr[nn.kneighbors(Xte, return_distance=False)].mean(1)


def aligned_features(members):
    """Every member's expression over the base member's (the first's) variable genes, taken by name. Where the members
    hold the same gene list (our generators: the observed dimensions), their stored values; otherwise (LineageSim,
    whose members each choose their own 2,000 variable genes) every member's values are computed alike from its
    counts of every gene, as the layout computes them: scaled to 10,000 per cell, then log1p. A cell of the same
    expression in two members then has the same features in both."""
    genes = members[0].genes
    if genes is None or all(M.genes == genes for M in members):
        return [M.X for M in members]
    out = []
    for M in members:
        C, names = M.all_counts()
        pos = {g: i for i, g in enumerate(names)}
        tot = np.asarray(C.sum(1)).ravel()
        X = C[:, [pos[g] for g in genes]].toarray().astype(float)
        out.append(np.log1p(X / np.where(tot > 0, tot, 1.0)[:, None] * 1e4))
    return out


def state_references(XB, XC, XH, rb, rc, rt, sb, yb, x_b, true_change):
    """The two state-only references, each trained on the base member and applied to every member's progenitors
    (rows rb, rc, rt of the aligned features XB, XC, XH): the transfer reference (k-nearest neighbours, k = 15,
    trained on the base member's scored cells sb and their clone readout yb), and the reader of the truth (ridge on
    the base member's progenitors' expression against their true probability of the fate, x_b, the penalty chosen by
    cross-validation). Both give R_B = 0 where the thinned member's progenitors keep the base expression; the
    reader's R_P marks what the progenitors' states carry of the change."""
    from sklearn.linear_model import RidgeCV
    tr = [knn_predict(XB[sb], yb, X[r])[:, FATE] for X, r in ((XB, rb), (XC, rc), (XH, rt))]
    rd = RidgeCV(alphas=np.logspace(-2, 4, 13)).fit(XB[rb], x_b)
    rp = [rd.predict(X[r]) for X, r in ((XB, rb), (XC, rc), (XH, rt))]
    def R(q):
        return float((q[1] - q[0]).mean() / true_change), float((q[2] - q[0]).mean() / true_change)
    (tp, tb), (dp, db) = R(tr), R(rp)
    return [dict(tool='state-only transfer reference', R_P=tp, R_B=tb),
            dict(tool='reader of the truth (ridge on the base progenitors)', R_P=dp, R_B=db, alpha=float(rd.alpha_),
                 r_base=float(np.corrcoef(rp[0], x_b)[0, 1]) if np.std(rp[0]) > 0 else None)]


def main(fb, fc, ft):
    B, C, H = Member(fb), Member(fc), Member(ft)
    keys = [k for k in B.early if k in C.key and k in H.key]
    rb = np.array([B.key[k] for k in keys])
    rc = np.array([C.key[k] for k in keys])
    rt = np.array([H.key[k] for k in keys])
    x_b, x_c, x_t = (M.z['p_true'][r, FATE] for M, r in ((B, rb), (C, rc), (H, rt)))
    true_change = float((x_c - x_b).mean())
    out = dict(base=B.name, changed=C.name, thinned=H.name, fate=B.ends[FATE], progenitors=len(keys),
               true_change=true_change, thinned_true_change=float((x_t - x_b).mean()),
               visibility=B.man.get('visibility'), seed=B.man.get('seed'), entrants=[])
    for tool in TOOLS:
        (Pb, nb), (Pc, nc), (Pt, nt) = B.shares(tool, rb), C.shares(tool, rc), H.shares(tool, rt)
        rec = dict(tool=tool, runs=[nb, nc, nt])
        if Pb is not None and Pc is not None and Pt is not None:
            # the members ran under different procedures of rule 1 (the default in one, the remedy in another)
            rec['mixed_rule1'] = len({nb, nc, nt}) > 1
            pb, pc, pt = Pb[rb, FATE], Pc[rc, FATE], Pt[rt, FATE]
            fb = np.all(np.isfinite(Pb[rb]), 1)
            if fb.sum() > 2:                  # the base member's level: ranking against the truth, and mean shares
                rec['base_corr_truth'] = float(np.corrcoef(pb[fb], x_b[fb])[0, 1]) if np.std(pb[fb]) > 0 else None
                rec['base_mean_share'] = [float(v) for v in Pb[rb][fb].mean(0)]
                rec['base_mean_truth'] = [float(v) for v in B.z['p_true'][rb][fb].mean(0)]
            # the progenitors covered in all three members (plan, section 33): R_P, R_B and the denominator over them
            cov = np.isfinite(pb) & np.isfinite(pc) & np.isfinite(pt)
            den = float((x_c[cov] - x_b[cov]).mean()) if cov.any() else 0.0
            ok = cov.any() and den != 0.0
            rec.update(coverage_members=[float(np.isfinite(q).mean()) for q in (pb, pc, pt)],
                       coverage_all=float(cov.mean()), true_change_covered=den if cov.any() else None,
                       R_P=float((pc[cov] - pb[cov]).mean() / den) if ok else None,
                       R_B=float((pt[cov] - pb[cov]).mean() / den) if ok else None)
            if rec['R_P'] is not None and rec['R_B'] is not None:
                rec['R_S'] = rec['R_P'] - rec['R_B']
        out['entrants'].append(rec)
    # The references: trained on clones (the scored cells and their readout)
    def readout(M):
        sc = M.z['scored']
        y = M.z['counts'] / M.z['counts'].sum(1, keepdims=True)
        return sc, y, M.z['clone_of_scored']
    sb, yb, cb = readout(B)
    XB, XC, XH = aligned_features([B, C, H])
    out['genes_aligned_by_name'] = not (B.genes is None or (B.genes == C.genes == H.genes))
    out['entrants'] += state_references(XB, XC, XH, rb, rc, rt, sb, yb, x_b, true_change)
    own = []
    for M, r in ((B, rb), (C, rc), (H, rt)):
        s, y, c = readout(M)
        m = T.clone_reference(M.X[s], y, c)                  # cross-fitted by clone on the training cells
        pred = knn_predict(M.X[s], y, M.X[r])[:, FATE]
        pos = {int(i): j for j, i in enumerate(s)}
        inside = np.array([int(i) in pos for i in r])
        pred[inside] = m[[pos[int(i)] for i in r[inside]], FATE]
        own.append(pred)
    out['entrants'].append(dict(tool="reference trained on each member's own clones",
                                R_P=float((own[1] - own[0]).mean() / true_change),
                                R_B=float((own[2] - own[0]).mean() / true_change)))
    path = os.path.join(OUT, f'{B.name}.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)
    print(f"{B.name}: {len(keys)} progenitors; true change of {B.ends[FATE]} {true_change:+.4f} (thinned "
          f"{out['thinned_true_change']:+.4f})")
    for r in out['entrants']:
        print(f"  {r['tool']:44s} R_P {r.get('R_P')}  R_B {r.get('R_B')}  runs {r.get('runs', '-')}")


if __name__ == '__main__':
    a = sys.argv[1:]
    for opt in ('--runs', '--out'):
        if opt in a:
            i = a.index(opt)
            path = a[i + 1] if os.path.isabs(a[i + 1]) else os.path.join(ROOT, a[i + 1])
            if opt == '--runs':
                RUNS = path
            else:
                OUT = path
            del a[i:i + 2]
    main(*a[:3])
