"""CPU-only, read-only structure extraction for report figures; run in an existing RDKit env.

Writes separate report-only geometry/2D drawings. No 3D embedding, optimization or docking.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from rdkit import Chem, rdBase, DataStructs, RDLogger
from rdkit.Chem import AllChem, Draw, rdDepictor
from sklearn.decomposition import PCA
from build_rep8_table import REP8_ORDER, find_repo_root
from report_support import read_tsv, MASTER, STAGING, guard_output, sha256

RDLogger.DisableLog('rdApp.*')


def poses(path):
    found = {}
    for m in Chem.SDMolSupplier(str(path), removeHs=True):
        if m is None:
            raise ValueError(f'Invalid preserved SDF record: {path}')
        keys = [m.GetProp(k) for k in ('candidate_id','chembl_id','denovo_id','compound_id') if m.HasProp(k)]
        if m.HasProp('_Name'): keys.append(m.GetProp('_Name').split('__')[0])
        cid = next((v for v in keys if v in REP8_ORDER), None)
        if cid and cid not in found:
            conf = m.GetConformer()
            found[cid] = {'atomic_numbers':[a.GetAtomicNum() for a in m.GetAtoms()],
                          'bonds':[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in m.GetBonds()],
                          'coordinates':[[float(x) for x in conf.GetAtomPosition(i)] for i in range(m.GetNumAtoms())],
                          'pose_name':m.GetProp('_Name') if m.HasProp('_Name') else cid}
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo',type=Path,default=Path.cwd())
    ap.add_argument('--out-dir',type=Path,default=STAGING/'structure_assets')
    a = ap.parse_args();repo=find_repo_root(a.repo);out=guard_output(a.out_dir,repo)
    out.mkdir(parents=True,exist_ok=True)
    rows=read_tsv(repo/MASTER); byid={r['candidate_id']:r for r in rows}
    fps=[]
    for r in rows:
        m=Chem.MolFromSmiles(r['canonical_smiles'])
        if m is None:raise ValueError(r['candidate_id'])
        fp=AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048)
        ar=np.zeros(2048,dtype=np.uint8);DataStructs.ConvertToNumpyArray(fp,ar);fps.append(ar)
    # Full SVD is deterministic and uses the same unchanged Morgan inputs.
    pca=PCA(n_components=2,svd_solver='full'); xy=pca.fit_transform(np.stack(fps))
    for cid in REP8_ORDER:
        m=Chem.MolFromSmiles(byid[cid]['canonical_smiles'])
        rdDepictor.SetPreferCoordGen(True)
        rdDepictor.Compute2DCoords(m)
        Draw.MolToFile(m,str(out/f'{cid}_2d.png'),size=(1000,680))
    sources=[MASTER];states={}
    for state in ('5HU1','4DJV'):
        merged={}
        for rel in [f'experiment/final_candidates_optionC/poses/final_tierC1_43_{state}_best_poses.sdf',
                    f'experiment/reinvent4_expansion/final_denovo_optionC/poses/final_denovo_tierC1_{state}_best_poses.sdf']:
            merged.update(poses(repo/rel));sources.append(rel)
        if set(merged)!=set(REP8_ORDER):raise ValueError(f'Missing poses: {state}')
        states[state]=merged
    payload={'rdkit_runtime':rdBase.rdkitVersion,'input_ids':[r['candidate_id'] for r in rows],
             'pca_xy':xy.tolist(),'explained_variance_ratio':pca.explained_variance_ratio_.tolist(),
             'fingerprint_definition':{'radius':2,'bits':2048,'useChirality':False},
             'poses':states,'source_sha256':{rel:sha256(repo/rel) for rel in sources}}
    (out/'geometry.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps({'status':'PASS','n':len(rows),'poses':16,'rdkit':rdBase.rdkitVersion,'output':str(out)}))


if __name__=='__main__':main()
