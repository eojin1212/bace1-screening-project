"""Independent stored-coordinate/contact/display audit for report-only figures (CPU only)."""
import argparse
import json
from pathlib import Path
from PIL import Image
from report_support import MASTER, STAGING, guard_output, read_json, read_tsv, sha256
from build_rep8_table import REP8_ORDER
from generate_report_figures import receptor, contact


def audit(repo):
    manifest=read_json(repo/STAGING/'figures/figure_manifest.json')
    g=read_json(repo/STAGING/'structure_assets/geometry.json')
    u={r['candidate_id']:r for r in read_tsv(repo/MASTER)}
    original={}
    for rel,key in [('experiment/final_candidates_optionC/final_candidates_optionC_185.tsv','chembl_id'),
                    ('experiment/reinvent4_expansion/final_denovo_optionC/final_denovo_optionC.tsv','denovo_id')]:
        original.update({r[key]:r for r in read_tsv(repo/rel)})
    errors=[];checks=[];deltas=[]
    for rel,h in manifest['source_sha256'].items():
        if sha256(repo/rel)!=h:errors.append('Source changed: '+rel)
    for state,name,prefix in [('5HU1','5HU1_ASP93m_ASP289H.pdb','docking'),('4DJV','4DJV_aligned_ASP93H_ASP289m.pdb','dock4djv')]:
        atoms,asp=receptor(repo/'experiment/docking_prep/receptors'/name)
        for cid in REP8_ORDER:
            ds=[contact(g['poses'][state][cid],asp[n])[0] for n in (93,289)]
            old=[float(original[cid][f'{prefix}_ASP{n}_dist_A']) for n in (93,289)]
            delta=max(abs(a-b) for a,b in zip(ds,old));deltas.append(delta)
            flags=(int(min(ds)<=3.5),int(max(ds)<=3.5))
            truth=tuple(int(u[cid][f'{prefix}_asp_{kind}_contact_le_3_5A']) for kind in ('any','dual'))
            if flags!=truth:errors.append(f'Contact flags mismatch: {cid}/{state}')
            if delta>.011:errors.append(f'Coordinate/TSV distance mismatch: {cid}/{state}: {delta}')
            if manifest['pose_distances_N_O_to_Asp_OD'][cid][state]!=ds:errors.append(f'Figure annotation mismatch: {cid}/{state}')
            checks.append({'candidate_id':cid,'state':state,'distance_raw':ds,'source_tsv_rounded':old,'max_abs_delta_A':delta,'flags':flags,'flags_match':flags==truth})
    if [f['num'] for f in manifest['figures']]!=list(range(1,9)):errors.append('Figure catalog numbering')
    for f in manifest['figures']:
        p=repo/f['path']
        if sha256(p)!=f['sha256']:errors.append('Image hash: '+str(p))
        with Image.open(p) as im:
            if min(im.info.get('dpi',(0,0)))<299.9:errors.append('Image DPI: '+str(p))
    return {'scope':'report figure definitions and stored-coordinate consistency, not docking rerun',
            'status':'PASS' if not errors else 'FAIL','errors':errors,'figures':8,'pose_checks':checks,
            'max_distance_deviation_A':max(deltas),'rdkit_runtime':g['rdkit_runtime'],
            'PCA_variance_ratio':g['explained_variance_ratio']}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=Path.cwd());ap.add_argument('--out',type=Path,default=STAGING/'tests/figure_contract_result.json')
    a=ap.parse_args();repo=a.repo.resolve();r=audit(repo);out=guard_output(a.out,repo);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(r,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(r,ensure_ascii=True));raise SystemExit(0 if not r['errors'] else 1)


if __name__=='__main__':main()
