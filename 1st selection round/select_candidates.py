"""Reproducible LGK panel selection; Python standard library only."""
import argparse
import csv
import json
from pathlib import Path

EXCLUDED = '''B3VI55 A0A0D2F3M7 G2Y974 A0A132BB43 T0KF64 R8BVC8 A0A4Q4QSZ4 C7YLB0 W2RYK1 X0LJC8 X0I294 Q4W9F0 M2WLT3 X0H673 G9MPI9 F0XT81 K2S338 B8ML62 G3XTZ1 Q2TYG1 A0A0F6B138 A0A0A1Z943 A0A3S3DBM8 B7HRD6'''.split()

def fasta(path):
    records = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError('Duplicate identifier: ' + name)
            records[name] = ''
        elif line.strip():
            records[name] += line.strip().upper()
    return records

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument('--seed', default='LGK.9')
    ap.add_argument('--min-coverage', type=float, default=0.80)
    ap.add_argument('--quotas', default='3,5,7,9,11', help='Five quotas, closest to most divergent')
    args = ap.parse_args()
    prefix = args.input_dir / args.input_dir.name
    seqs = fasta(Path(str(prefix) + '.sqr.fa'))
    raw = fasta(Path(str(prefix) + '.sequence'))
    assert len(set(map(len, seqs.values()))) == 1
    assert set(seqs) == set(raw)
    assert all(s.replace('-', '') == raw[k] for k, s in seqs.items())
    ids, matrix = [], []
    for line in Path(str(prefix) + '.pim').read_text().splitlines():
        parts = line.split()
        if parts and parts[0].endswith(':') and parts[0][:-1].isdigit():
            ids.append(parts[1]); matrix.append(list(map(float, parts[2:])))
    assert set(ids) == set(seqs) and all(len(row) == len(ids) for row in matrix)
    idx = {k: i for i, k in enumerate(ids)}
    assert all(matrix[i][i] == 100 for i in range(len(ids)))
    assert all(abs(matrix[i][j]-matrix[j][i]) < .011 for i in range(len(ids)) for j in range(i))
    seed = seqs[args.seed]
    cols = [i for i, aa in enumerate(seed) if aa != '-']
    old = sorted(set(EXCLUDED) & set(seqs))
    old_sequences = {raw[k] for k in old} | {raw[args.seed]}
    rows, eligible = {}, []
    for k, s in seqs.items():
        cov = sum(s[i] != '-' for i in cols) / len(cols)
        pid = matrix[idx[k]][idx[args.seed]]
        reasons = []
        if k == args.seed: reasons.append('seed')
        if k in EXCLUDED: reasons.append('already_planned_accession')
        if k not in EXCLUDED and k != args.seed and raw[k] in old_sequences:
            reasons.append('identical_sequence_to_planned_or_seed')
        if cov < args.min_coverage: reasons.append('low_seed_coverage')
        if any(c not in 'ACDEFGHIKLMNPQRSTVWY' for c in raw[k]): reasons.append('nonstandard_residue')
        rows[k] = dict(accession=k, identity_to_LGK9_pct=pid,
                       divergence_from_LGK9_pct=round(100-pid, 2),
                       seed_coverage_pct=round(100*cov, 2), length_aa=len(raw[k]),
                       status=';'.join(reasons) or 'eligible')
        if not reasons: eligible.append(k)
    # Equal-width bands in observed eligible PIM divergence; larger quotas farther out.
    lo = min(rows[k]['divergence_from_LGK9_pct'] for k in eligible)
    hi = max(rows[k]['divergence_from_LGK9_pct'] for k in eligible)
    width = (hi-lo)/5
    quotas = list(map(int, args.quotas.split(',')))
    assert len(quotas) == 5 and all(q >= 0 for q in quotas)
    for k in eligible:
        rows[k]['band'] = min(4, int((rows[k]['divergence_from_LGK9_pct']-lo)/width))+1
    # Gap-aware distances use all alignment columns; double gaps are ignored.
    # Unlike PIM, these distances penalize aligned insertion/deletion differences.
    cache = {}
    def distance(a, b):
        key = tuple(sorted((a,b)))
        if key not in cache:
            pairs = [(x,y) for x,y in zip(seqs[a],seqs[b]) if x != '-' or y != '-']
            cache[key] = sum(x != y for x,y in pairs)/len(pairs)
        return cache[key]
    chosen, anchors = [], old + [args.seed]
    bins = []
    for band, quota in enumerate(quotas, 1):
        pool = [k for k in eligible if rows[k]['band'] == band]
        available = len(pool)
        if available < quota:
            raise ValueError(f'Band {band}: {available} candidates for {quota} slots; adjust quotas/coverage')
        for _ in range(quota):
            # Deterministic farthest-first selection, seeded by the existing panel.
            score = {k: min(distance(k,a) for a in anchors) for k in pool}
            best = sorted(pool, key=lambda k: (-score[k], -rows[k]['seed_coverage_pct'], k))[0]
            rows[best]['selection_min_distance_pct'] = round(100*score[best], 2)
            rows[best]['selection_order'] = len(chosen)+1
            rows[best]['status'] = 'selected'
            chosen.append(best); anchors.append(best); pool.remove(best)
            # Do not spend another slot on the same protein sequence.
            pool = [k for k in pool if raw[k] != raw[best]]
            if len(pool) < quota - sum(rows[k]['band'] == band for k in chosen):
                raise ValueError('Too few unique sequences in band')
        bins.append(dict(band=band, divergence_min_pct=round(lo+(band-1)*width,3),
                         divergence_max_pct=round(lo+band*width,3), eligible=available, selected=quota))
    for k in chosen:
        near = min((a for a in old+chosen if a != k), key=lambda a:(distance(k,a),a))
        rows[k]['nearest_panel_accession'] = near
        rows[k]['nearest_panel_gapaware_identity_pct'] = round(100*(1-distance(k,near)),2)
    assert len(chosen) == sum(quotas) and not set(chosen) & set(EXCLUDED)
    assert len({raw[k] for k in chosen}) == len(chosen)
    out = args.output_dir; out.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for r in rows.values() for key in r))
    def write_csv(name, records):
        with (out/name).open('w', newline='', encoding='utf-8-sig') as f:
            writer = csv.DictWriter(f, fieldnames=fields); writer.writeheader(); writer.writerows(records)
    write_csv('selected_35.csv', [rows[k] for k in chosen])
    write_csv('all_candidates_audit.csv', [rows[k] for k in sorted(rows)])
    (out/'selected_35.fasta').write_text(''.join('>'+k+'\n'+'\n'.join(raw[k][i:i+60] for i in range(0,len(raw[k]),60))+'\n' for k in chosen))
    (out/'selected_accessions.txt').write_text('\n'.join(chosen)+'\n')
    summary = dict(seed=args.seed, seed_length=len(cols), alignment_columns=len(seed),
                   total_sequences=len(seqs), min_coverage=args.min_coverage,
                   excluded_accessions=EXCLUDED, planned_found=old,
                   planned_not_found=sorted(set(EXCLUDED)-set(seqs)), eligible=len(eligible),
                   bands=bins, selected=chosen, overlap_with_planned=[],
                   checks=['Alignment matches input sequences', 'PIM IDs and dimensions match',
                           'PIM symmetric with 100% diagonal', 'No excluded accessions selected',
                           'No duplicate selected sequences', 'No sequence identical to seed/planned selected'])
    (out/'selection_summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__ == '__main__':
    main()
