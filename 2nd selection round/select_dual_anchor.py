"""Select a dual-anchor LGK panel from Clustal outputs (standard library)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from select_candidates import fasta

PAIRS = '''B3VI55 UPI000177931E
A0A0D2F3M7 UPI0005C01184
G2Y974 UPI00022A0AE0
A0A132BB43 UPI00078B0C71
T0KF64 UPI0003889973
R8BVC8 UPI00032D4353
A0A4Q4QSZ4 UPI0010E82FB5
C7YLB0 UPI0001B67957
W2RYK1 UPI0003DB1A3C
X0LJC8 UPI00042FFA6B
X0I294 UPI00021C5142
Q4W9F0 UPI000051ED5D
M2WLT3 UPI0002B7ACF5
X0H673 UPI0004304EB9
G9MPI9 UPI000239824F
F0XT81 UPI0001FEFED7
K2S338 UPI00028EF567
B8ML62 UPI00018E6C34
G3XTZ1 UPI00022D1DEA
Q2TYG1 UPI0000678724
A0A0F6B138 UPI00000CD080
A0A0A1Z943 UPI00052C1D8C
A0A3S3DBM8 UPI000FE9A2EF
B7HRD6 UPI000169BF1D'''

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input-dir', type=Path, required=True)
    ap.add_argument('--output-dir', type=Path, required=True)
    ap.add_argument('--min-coverage', type=float, default=.8)
    ap.add_argument('--close-identity', type=float, default=70., help='Minimum PIM identity to BOTH anchors for close group')
    ap.add_argument('--quotas', default='3,5,7,9,11', help='Close group, then four increasing joint-divergence bands')
    args = ap.parse_args()
    quotas = list(map(int,args.quotas.split(',')))
    if len(quotas) != 5 or min(quotas) < 0: raise ValueError('Five nonnegative quotas required')
    prefix = args.input_dir / args.input_dir.name
    paths = {ext:Path(str(prefix)+ext) for ext in ['.sqr.fa','.sequence','.pim']}
    seqs, raw = fasta(paths['.sqr.fa']), fasta(paths['.sequence'])
    if len(set(map(len,seqs.values()))) != 1 or set(seqs)!=set(raw): raise ValueError('Invalid alignment')
    if any(s.replace('-','')!=raw[k] for k,s in seqs.items()): raise ValueError('Alignment/input mismatch')
    ids, mat = [], []
    for line in paths['.pim'].read_text().splitlines():
        t=line.split()
        if t and t[0].endswith(':') and t[0][:-1].isdigit():
            ids.append(t[1]); mat.append(list(map(float,t[2:])))
    n=len(ids); index={k:i for i,k in enumerate(ids)}
    if len(index)!=n or set(ids)!=set(seqs) or any(len(r)!=n for r in mat): raise ValueError('PIM mismatch')
    if any(mat[i][i]!=100 for i in range(n)): raise ValueError('Bad PIM diagonal')
    if any(abs(mat[i][j]-mat[j][i])>.011 for i in range(n) for j in range(i)): raise ValueError('Asymmetric PIM')
    pairs=[line.split() for line in PAIRS.splitlines()]
    excluded={k for pair in pairs for k in pair}
    # Require the supplied UniParc references, including the four previously missing proteins.
    if any(upi not in raw for _,upi in pairs): raise ValueError('A supplied UniParc reference is missing')
    anchors=['LGK.9','G9MPI9']
    if any(k not in raw for k in anchors): raise ValueError('Anchor missing')
    alias_audit=[]
    for uniprot,upi in pairs:
        alias_audit.append(dict(uniprot=uniprot,uniparc=upi,uniprot_present=uniprot in raw,
                                uniparc_present=upi in raw,
                                sequences_identical=(raw[uniprot]==raw[upi]) if uniprot in raw else None))
    cols={a:[i for i,c in enumerate(seqs[a]) if c!='-'] for a in anchors}
    reference_ids=sorted(excluded & set(raw))
    reference_seqs={raw[k] for k in reference_ids+anchors}
    rows={}; eligible=[]
    for k,s in seqs.items():
        pid=[mat[index[k]][index[a]] for a in anchors]
        cov=[sum(s[i]!='-' for i in cols[a])/len(cols[a]) for a in anchors]
        reasons=[]
        if k in anchors: reasons.append('anchor')
        if k in excluded: reasons.append('original_panel_alias')
        if k not in excluded and k not in anchors and raw[k] in reference_seqs: reasons.append('identical_to_original_panel_or_anchor')
        if min(cov)<args.min_coverage: reasons.append('low_coverage_to_one_or_both_anchors')
        if any(c not in 'ACDEFGHIKLMNPQRSTVWY' for c in raw[k]): reasons.append('nonstandard_residue')
        close=min(pid)>=args.close_identity
        rows[k]=dict(accession=k,identity_to_LGK9_pct=pid[0],identity_to_G9MPI9_pct=pid[1],
                     divergence_to_LGK9_pct=round(100-pid[0],2),divergence_to_G9MPI9_pct=round(100-pid[1],2),
                     joint_divergence_pct=round(100-max(pid),2),worst_anchor_identity_pct=min(pid),
                     identity_difference_LGK9_minus_G9MPI9_pct=round(pid[0]-pid[1],2),
                     coverage_LGK9_pct=round(100*cov[0],2),coverage_G9MPI9_pct=round(100*cov[1],2),
                     length_aa=len(raw[k]),status=';'.join(reasons) or 'eligible',group='close_to_both' if close else '')
        if not reasons: eligible.append(k)
    remaining=[k for k in eligible if rows[k]['group']!='close_to_both']
    lo=min(rows[k]['joint_divergence_pct'] for k in remaining)
    hi=max(rows[k]['joint_divergence_pct'] for k in remaining)
    width=(hi-lo)/4
    if width<=0: raise ValueError('No divergence range')
    for k in remaining:
        band=min(3,int((rows[k]['joint_divergence_pct']-lo)/width))+1
        rows[k]['group']=f'joint_divergence_{band}'
    groups=['close_to_both']+[f'joint_divergence_{i}' for i in range(1,5)]
    # Cache gap-aware full-alignment distances. Ignore double gaps only.
    cache={}
    def dist(a,b):
        key=tuple(sorted((a,b)))
        if key not in cache:
            aa,bb=seqs[a],seqs[b]
            denom=sum(x!='-' or y!='-' for x,y in zip(aa,bb))
            cache[key]=sum(x!=y for x,y in zip(aa,bb))/denom
        return cache[key]
    chosen=[]; panel=list(dict.fromkeys(reference_ids+anchors)); selected_sequences=set()
    group_summary=[]
    for group,quota in zip(groups,quotas):
        pool=[k for k in eligible if rows[k]['group']==group]
        available=len(pool)
        for _ in range(quota):
            pool=[k for k in pool if raw[k] not in selected_sequences]
            if not pool: raise ValueError('Insufficient unique eligible candidates in '+group)
            # Seed the first close pick with the most balanced similarity to BOTH.
            if group=='close_to_both' and not chosen:
                best=sorted(pool,key=lambda k:(-rows[k]['worst_anchor_identity_pct'],k))[0]
            else:
                scores={k:min(dist(k,a) for a in panel) for k in pool}
                best=sorted(pool,key=lambda k:(-scores[k],-min(rows[k]['coverage_LGK9_pct'],rows[k]['coverage_G9MPI9_pct']),k))[0]
            rows[best]['selection_min_gapaware_distance_pct']=round(100*min(dist(best,a) for a in panel),2)
            rows[best]['selection_order']=len(chosen)+1
            rows[best]['status']='selected'
            chosen.append(best);panel.append(best);selected_sequences.add(raw[best]);pool.remove(best)
        group_summary.append(dict(group=group,eligible_records=available,selected=quota,
                                  lower_joint_divergence_pct=None if group==groups[0] else round(lo+(groups.index(group)-1)*width,4),
                                  upper_joint_divergence_pct=None if group==groups[0] else round(lo+groups.index(group)*width,4)))
    original_selection=Path(__file__).parent/'selected_accessions.txt'
    previous=set(original_selection.read_text().split()) if original_selection.exists() else set()
    for k in chosen:
        near=min((a for a in panel if a!=k),key=lambda a:(dist(k,a),a))
        rows[k]['nearest_panel_id']=near
        rows[k]['nearest_panel_gapaware_identity_pct']=round(100*(1-dist(k,near)),2)
        rows[k]['in_previous_35']=k in previous
    if len(chosen)!=sum(quotas) or set(chosen)&excluded or len(selected_sequences)!=len(chosen): raise ValueError('Selection check failed')
    if any(raw[k] in reference_seqs for k in chosen): raise ValueError('Reference sequence duplicate selected')
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(key for r in rows.values() for key in r))
    def csvout(name,records,fieldnames):
        with (out/name).open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.DictWriter(f,fieldnames=fieldnames);w.writeheader();w.writerows(records)
    csvout('selected_35.csv',[rows[k] for k in chosen],fields)
    csvout('all_candidates_audit.csv',[rows[k] for k in sorted(rows)],fields)
    csvout('original_24_alias_audit.csv',alias_audit,list(alias_audit[0]))
    (out/'selected_accessions.txt').write_text('\n'.join(chosen)+'\n')
    (out/'selected_35.fasta').write_text(''.join('>'+k+'\n'+'\n'.join(raw[k][i:i+60] for i in range(0,len(raw[k]),60))+'\n' for k in chosen))
    summary=dict(input_directory=str(args.input_dir),input_sha256={ext:hashlib.sha256(p.read_bytes()).hexdigest() for ext,p in paths.items()},
                 anchors=anchors,anchor_identity_pct=mat[index[anchors[0]]][index[anchors[1]]],
                 total_sequences=n,alignment_columns=len(next(iter(seqs.values()))),eligible=len(eligible),
                 min_coverage_both=args.min_coverage,close_identity_both_pct=args.close_identity,quotas=quotas,
                 joint_divergence_definition='100 - max(identity_to_LGK9, identity_to_G9MPI9)',
                 groups=group_summary,selected=chosen,overlap_original_24_aliases=[],
                 same_sequences_as_original_24=0,retained_from_previous_35=sorted(set(chosen)&previous),
                 replaced_from_previous_35=sorted(previous-set(chosen)),
                 original_24_alias_audit=alias_audit)
    (out/'selection_summary.json').write_text(json.dumps(summary,indent=2))
    note=f'''Dual-anchor LGK candidate selection

Input: {args.input_dir}
The paths attached in chat named the older December 2 job. The newer December 8 job was found in Downloads and used because it contains all 24 supplied UniParc references, unlike the older job. Originals were not modified.

Anchors: LGK.9 and G9MPI9. Their supplied PIM identity is {summary['anchor_identity_pct']}%.
Header metadata such as status=inactive was not interpreted as experimental activity.

35 candidates selected, excluding both aliases of every original enzyme and any sequence identical to an available original reference or either anchor. References with different UniProt and UniParc sequences are both excluded and both used for diversity comparisons; no assumption of sequence equivalence is made.

Parameters: minimum reference-column coverage {100*args.min_coverage}% independently against each anchor; no catalytic-site or domain filters; standard amino acids only. Taxonomy is assumed from the supplied fungal cluster and was not independently verified.

Close group: minimum {args.close_identity}% Clustal PIM identity to EACH anchor. First pick maximizes the lower of the two identities. Remaining close picks maximize panel diversity within this same constraint.
Other groups: four equal-width bands in joint divergence over eligible non-close candidates. Joint divergence = 100 - maximum(identity to LGK.9, identity to G9MPI9); consequently, high joint divergence requires divergence from BOTH anchors. This is sequence dissimilarity, not evolutionary substitution distance. An average would incorrectly classify sequences close to one anchor as distant from both.
Quotas: {quotas}, ordered close group then four increasing joint-divergence bands. Band quotas are unequal by design, not proportional to abundance. The non-close groups may contain sequences preferentially similar to one anchor; individual identities and their difference are reported.

Within each divergence group: deterministic farthest-first selection maximizes the minimum gap-aware full-alignment distance to all available original-panel records, both anchors and already selected candidates. Gap-aware distance counts mismatches plus residue-gap pairs over columns with at least one residue; double gaps are ignored. Groups are processed closest first. Exact sequence duplicates are excluded across all selected groups. This greedy heuristic samples different sequence directions; it does not optimize a global objective or predict activity. Gap-aware diversity scores and Clustal PIM identities use different definitions and are labeled separately.

Verification: input alignment and unaligned FASTA sequence correspondence; equal alignment lengths; PIM IDs, dimensions, diagonal and symmetry; all 24 UniParc references present; no excluded aliases or identical original reference sequences selected; 35 unique candidate sequences. Full record filtering is in all_candidates_audit.csv. original_24_alias_audit.csv lists sequence agreement between the supplied aliases.

Retained from the previous panel: {len(set(chosen)&previous)} of 35. Overlap with that earlier NEW panel was allowed; only the user's original 24 were excluded.
Highly divergent alignment regions should be checked before ordering. An 80% coverage screen permits substantial gaps and is an explicit adjustable assumption.

Reproduce using select_dual_anchor.py (kept beside select_candidates.py):
--input-dir PATH_TO_JOB_DIRECTORY --output-dir OUTPUT_DIRECTORY
Optional: --min-coverage 0.80 --close-identity 70 --quotas 3,5,7,9,11
'''
    (out/'selection_notes.txt').write_text(note,encoding='utf-8')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['input_sha256','original_24_alias_audit']},indent=2))
    print('Alias sequence disagreements:',[r for r in alias_audit if r['sequences_identical'] is False])

if __name__=='__main__': main()
