#!/usr/bin/env python
"""v1.4.0: report-only preflight contract with unrounded source values and explicit scopes.

No model inference, statistical re-fitting or modification of experiment/. Historical
source interpretations are not promoted to current conclusions. Fail on missing files,
canonical count mismatches, figure provenance/DPI errors or representative arithmetic.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from PIL import Image
from build_rep8_table import find_repo_root, load_rep8_ground_truth, render_table7_markdown
from report_support import (VERSION, STAGING, MASTER, read_json, read_tsv, sha256,
                            guard_output, support_tables, percent)


def collect(repo, figures_dir):
    idx=read_json(repo/'experiment/REPORT_DATA_INDEX.json');p1=idx['priority_1_ssot_remediation'];p2=idx['priority_2_stage_evidence'];c=idx['verified_canonical_counts']
    masters={k:read_tsv(repo/v) for k,v in p1['master_tables'].items() if v.endswith('.tsv')}
    u=masters['unified_647_audited'];core=masters['unified_tierC1_146_audited'];other=masters['unified_tierC2_501_audited']
    ids=lambda rows:{r['candidate_id'] for r in rows}
    scaff=lambda rows:{r['murcko_scaffold_nonisomeric'] for r in rows if r['murcko_scaffold_nonisomeric']}
    checks={'unified':(len(u),647),'core':(len(core),146),'expansion':(len(other),501),
            'unknown':(len(masters['untested_645_audited']),645),'known':(len(masters['known_bace1_rediscoveries_2']),2),
            'unique_ids':(len(ids(u)),647),'tier_overlap':(len(ids(core)&ids(other)),0),
            'tier_union':(int(ids(core)|ids(other)==ids(u)),1),
            'activity_overlap':(len(ids(masters['untested_645_audited'])&ids(masters['known_bace1_rediscoveries_2'])),0),
            'activity_union':(int(ids(masters['untested_645_audited'])|ids(masters['known_bace1_rediscoveries_2'])==ids(u)),1),
            'scaffolds':(len(scaff(u)),318),'core_scaffolds':(len(scaff(core)),86)}
    errors=[f'Count/set mismatch {k}: {a} != {b}' for k,(a,b) in checks.items() if a!=b]
    for key,value in [('unified_final_total',647),('unified_tierC1',146),('unified_tierC2',501),('unified_untested_candidates',645),('unified_known_bace1_rediscoveries',2),('unified_nonisomeric_murcko_scaffolds',318)]:
        if c[key]!=value:errors.append(f'Index mismatch: {key}')
    raw_stages={k:read_json(repo/v) for k,v in p2['funnel_summaries_json'].items()}
    statistics={k:read_tsv(repo/v) for k,v in p1['statistics_fdr_and_cluster'].items()}
    stage2=raw_stages['stage2_bace_extval']['scaffold_holdout'];admet=raw_stages['stage4_admet_extval']['endpoints']
    thresholds=raw_stages['stage4_admet_tier_selection']['criteria_final']
    gate2={}
    for protocol,pdata in raw_stages['stage6_gate2_gate3']['gate2_clinical'].items():
        drugs=pdata['drugs']
        gate2[protocol]={'n':len(drugs),'any':sum(min(r['ASP93_dist_A'],r['ASP289_dist_A'])<=3.5 for r in drugs),
                         'dual':sum(max(r['ASP93_dist_A'],r['ASP289_dist_A'])<=3.5 for r in drugs),
                         'asp93':sum(r['ASP93_dist_A']<=3.5 for r in drugs),
                         'asp289':sum(r['ASP289_dist_A']<=3.5 for r in drugs),'source_rows':drugs}
    groups={'ChEMBL':[r for r in u if r['source_cohort']=='ChEMBL37_VS'],'REINVENT4':[r for r in u if r['source_cohort']!='ChEMBL37_VS'],'unified':u,'C1':core}
    profiles={}
    for name,rr in groups.items():
        n=len(rr)
        profiles[name]={'n':n,'Low_AD_count':sum(r['ad_tier_moleculenet_bace1513'].startswith('Low') for r in rr),
                        'regression_warning_count':sum(int(r['warning_unreliable_reg_extrapolation']) for r in rr),
                        'multiple_isomers_count':sum(int(r['n_isomers_enumerated'])>1 for r in rr),
                        'high_spread_flag_count':sum(int(r['chiral_resolution_flag']) for r in rr),
                        'DILI_ge_05_count':sum(float(r['DILI'])>=.5 for r in rr),'hERG_ge_05_count':sum(float(r['hERG'])>=.5 for r in rr)}
    # Keep original figure checks and add the report-only figure catalog integrity.
    original_figures={}
    for key,rel in p2['publication_figures_300dpi'].items():
        p=repo/rel
        if not p.exists():errors.append(f'Missing original figure: {rel}');continue
        with Image.open(p) as im:
            dpi=im.info.get('dpi',(0,0));original_figures[key]={'path':rel,'pixels':im.size,'dpi':dpi}
            if min(dpi)<299.9:errors.append(f'Original figure DPI<300: {rel}')
    manifest=read_json(figures_dir/'figure_manifest.json')
    if [f['num'] for f in manifest['figures']]!=list(range(1,9)):errors.append('Report figure catalog must be exactly1..8')
    for f in manifest['figures']:
        p=repo/f['path']
        if sha256(p)!=f['sha256']:errors.append(f'Figure hash mismatch: {p}')
        with Image.open(p) as im:
            if min(im.info.get('dpi',(0,0)))<299.9:errors.append(f'Report figure DPI<300: {p}')
    recs=load_rep8_ground_truth(repo)
    # Regenerated panels are derived from the master, never read from a manually edited table JSON.
    tables,_=support_tables(repo);tables['7']=render_table7_markdown(recs)
    source_paths={'experiment/REPORT_DATA_INDEX.json',MASTER,*p1['statistics_fdr_and_cluster'].values(),*p2['funnel_summaries_json'].values()}
    return {'schema_version':VERSION,'status':'FAIL' if errors else 'PASS','errors':errors,
            'scope':'stored-evidence consistency and report-component preparation; not full research reproduction or final-report approval',
            'canonical_funnel_counts':c,'checks':checks,'source_sha256':{rel:sha256(repo/rel) for rel in sorted(source_paths)},
            'gnn_external_metrics_unrounded':stage2,'admet_external_metrics_unrounded':admet,
            'raw_stage_evidence':raw_stages,
            'novelty_index_summary':read_json(repo/'experiment/reinvent4_expansion/inputs/chembl37_novelty_index_summary.json'),
            'applied_criteria_unrounded':thresholds,'gate2_contact_counts':gate2,
            'gate3_5HU1_raw':raw_stages['stage6_gate2_gate3']['gate3B_validation_lockbox'],
            'gate3_4DJV_raw':raw_stages['stage8_chembl_4djv']['step1_4djv_external_validation'],
            'statistics_rows_unrounded':statistics,'candidate_profiles':profiles,
            'known_active_rows':masters['known_bace1_rediscoveries_2'],
            'representative_records_unrounded':recs,'tables_markdown':tables,
            'environment_manifest':read_json(repo/p1['reproducibility']['docker_and_environment_manifest']),
            'original_figures_checked':original_figures,'report_figure_manifest':manifest,
            'scientific_contract':{
                'AD_actual_input':1513,'unique_parent_count_other_purpose':1512,'AD_note':'Low AD: low reference similarity, actual pretraining split unknown',
                'stereochemistry':'multiple_isomers183/C1 58; high-spread flags67/C1 24',
                'sensitivity_scope':'462/183 and103/41; BH7 per comparison. Not all conclusions unchanged; hERG differs.',
                'gate1':'fresh0.308: comparator Asp93H;0.949: final Asp289H with crystal-ring-controlled input. Final fresh0.308 not verified.',
                'asp_contact':'ligand N/O to matching receptor Asp93/Asp289 OD1/OD2 minimum distance<=3.5A',
                'track_inputs':{'A':43,'B':180,'C_transfer':153,'C_validation':27,'initial_RL_memory':43},
                'statistics_families':'molecule global69/within23; scaffold median11; known-active exclusion7. Preserve metric and analysis unit.',
                'joint_pareto':'max two-state LLE; table5/figure4 use5HU1 LLE. Mixed reward/nonreward objectives.',
                'pretraining_status':'3946221 Calibration included;3965121 external split excluded; both pretraining unknown',
                'writing_rules':'skill/bace1-screening-report/references/report_wide_writing_rules.md',
                'full_review':'skill/bace1-screening-report/plans/2026-12-19-integrated-revision-implementation-plan.md'}}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=Path.cwd());ap.add_argument('--out',type=Path)
    ap.add_argument('--figures-dir',type=Path,default=STAGING/'figures');a=ap.parse_args();repo=find_repo_root(a.repo)
    pack=collect(repo,a.figures_dir.resolve());text=json.dumps(pack,ensure_ascii=False,indent=2)
    if a.out:
        out=guard_output(a.out,repo);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(text,encoding='utf-8')
        print(json.dumps({'status':pack['status'],'output':str(out),'errors':pack['errors']}))
    else:print(text)
    raise SystemExit(0 if not pack['errors'] else 1)


if __name__=='__main__':main()
