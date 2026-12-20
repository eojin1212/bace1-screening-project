"""CPU-only report-tool regression and component layout fixtures, never a report draft.

The Markdown fixture contains only component labels, a body-font sample, generated
table fragments, numeric reference examples and figures. No report narrative is authored.
"""
from __future__ import annotations
import argparse
import copy
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1]
SCRIPTS=ROOT/'skill/bace1-screening-report/scripts'
sys.path.insert(0,str(SCRIPTS));sys.path.insert(0,str(ROOT/'scripts'))
from report_support import fixed, percent, percent_points, pq, numeric_citations, support_tables, rep8_panels, guard_output, read_json, sha256, reference_entry
from build_rep8_table import load_rep8_ground_truth, render_legacy_table7_markdown
from validate_report import (extract_md_tables, extract_docx_tables, verify_rep8_table,
                             verify_expected_tables, latest_scientific_errors, check_docx_body_font,
                             verify_legacy_citations)
from independent_report_audit import audit_solar_jsonl, audit_script_integrity, audit_pdf_table_cells

OUT=ROOT/'report/preimplementation/v140/tests'


def citations_fixture():
    papers=read_json(ROOT/'skill/bace1-screening-report/references/bibliography_provenance_v132.json')['papers']
    entries=[]
    for n,p in enumerate(papers,1):
        entries.append(f"[{n}] {reference_entry(p)}")
    return ' '.join(f'[{n}]' for n in range(1,24))+'\n\n### 8.4 참고문헌\n\n'+'\n\n'.join(entries)+'\n',papers


def component_fixture():
    tables,_=support_tables(ROOT);tables['7']=rep8_panels(load_rep8_ground_truth(ROOT))
    content=['# COMPONENT LAYOUT TEST — v1.4.0','', '본문 글꼴 시험: 가나다 ABC 11 pt. 보고서 본문이 아닌 구성 요소 시험 문서.', '']
    for key in ['2','3','4','5A','5B','6','7']:content.extend([tables[key],''])
    catalog=read_json(ROOT/'report/preimplementation/v140/figures/figure_manifest.json')['figures']
    for f in catalog:
        content.extend([f"![그림 {f['num']}. 구성 요소 배치 시험]({f['path']}){{width={'16.5' if f['num']>=7 else '15.8'}}}",''])
    cite,_=citations_fixture();content.append(cite)
    OUT.mkdir(parents=True,exist_ok=True);path=OUT/'components.md';path.write_text('\n'.join(content),encoding='utf-8')
    return path,tables


class ContractRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records=load_rep8_ground_truth(ROOT)
        cls.panels=rep8_panels(cls.records)
        cls.tables=extract_md_tables(cls.panels)
        cls.cite,cls.papers=citations_fixture()

    def test_display_single_rounding_and_units(self):
        self.assertEqual(fixed('0.7394779920578003',3),'0.739')
        self.assertEqual(percent('0.8214676889375685'),'82.1%')
        self.assertEqual(percent('0.8070'),'80.7%')
        self.assertEqual(percent_points('0.8070291777188329','0.7725464190981433'),'3.4%p')
        self.assertEqual(fixed('1.2345',3),'1.235')
        self.assertEqual(fixed('123456789012345678901234567890',7),'123456789012345678901234567890.0000000')
        self.assertNotEqual(fixed('0.7394779920578003',3),fixed(fixed('0.7394779920578003',4),3))

    def test_pq_nonzero_boundary_significance(self):
        for raw in ['1.7364718260596706e-10','7.630164415781357e-5','0.04999999','0.05000001','0.658792622658112']:
            value=float(pq(raw));self.assertNotEqual(value,0);self.assertEqual(value<.05,float(raw)<.05)
        for bad in ['-0.01','1.1','nan']:
            with self.assertRaises(ValueError):pq(bad)

    def test_numeric_citations_23_identifiers(self):
        self.assertTrue(numeric_citations(self.cite,self.papers)['pass'])
        for mutate in [lambda t:t.replace('[1] ','[24] ',1),lambda t:t.replace('[2] ','',1),
                       lambda t:t.replace('[1] [2]','[2] [1]',1),
                       lambda t:t.replace(self.papers[0]['title'],'Fabricated title'),
                       lambda t:t.replace(self.papers[0].get('doi') or self.papers[0]['arxiv'],'10.9999/unregistered')]:
            with self.subTest(mutation=str(mutate)):self.assertFalse(numeric_citations(mutate(self.cite),self.papers)['pass'])
        # Brackets within DOI and coauthors never become separate papers.
        self.assertEqual(numeric_citations(self.cite,self.papers)['bibliography_papers_count'],23)

    def test_numeric_ranges_and_reuse(self):
        text=self.cite.replace(' '.join(f'[{n}]' for n in range(1,24)),'[1–23] [2, 5]')
        self.assertTrue(numeric_citations(text,self.papers)['pass'])
        self.assertFalse(numeric_citations(text.replace('[1–23]','[23–1]'),self.papers)['pass'])

    def test_bibliography_display_fields_required(self):
        p=self.papers[0]
        for value in [p['authors'][0],str(p['year']),p['journal']]:
            bad=self.cite.replace(value,'OMITTED',1)
            self.assertFalse(numeric_citations(bad,self.papers)['pass'],value)

    def test_dili_threshold_pairing_and_gate_purposes(self):
        expected,sources=support_tables(ROOT)
        row=extract_md_tables(expected['3'])[0][1][-1]
        self.assertEqual(row[3],'55.4% / 55.0%')
        self.assertEqual(row[4],'≥0.500; 경고 전용')
        raw=sources['admet_external']['DILI']
        self.assertEqual(raw['lockbox_metrics']['by_threshold']['default_0.5']['threshold'],0.5)
        self.assertEqual(raw['selected_thresholds']['safety_focused'],0.11820433288812637)
        self.assertIn('83.3%·21.7%',expected['3'])
        for row in extract_md_tables(expected['4'])[0][1]:
            self.assertGreater(len(row[0].split(' · ')[1]),5)

    def test_figure_warning_medians_and_reasons(self):
        from unittest.mock import patch
        import generate_report_figures as figures
        import matplotlib.pyplot as plt
        figures.configure_style()
        with patch.object(figures,'finish',side_effect=lambda fig,*args:fig):
            fig=figures.make_fig2(ROOT,OUT)
            legend=[s.get_text() for s in fig.legends[0].get_texts()]
            self.assertTrue(any('경고 ≥0.50' in s for s in legend))
            self.assertTrue(any('선별 상한 0.739' in s for s in legend));plt.close(fig)
            fig=figures.make_fig6(ROOT,OUT)
            d=figures.pd.read_csv(ROOT/'experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv',sep='\t')
            ch=d.source_cohort.eq('ChEMBL37_VS');core=d.final_tier.eq('Tier_C1_Core')
            expected=[f'{d[mask].max_2state_CNNaffinity.median():.2f}' for mask in [ch,~ch,ch&core,~ch&core]]
            self.assertEqual([t.get_text() for t in fig.axes[0].texts],expected);plt.close(fig)
            g=read_json(ROOT/'report/preimplementation/v140/structure_assets/geometry.json')
            fig=figures.make_fig5(ROOT,OUT,g)
            notes=' '.join(t.get_text() for t in fig.texts)
            for term in ['동시 소속 7종','B285','14.6%','정밀 유사도가 아님']:self.assertIn(term,notes)
            plt.close(fig)
            for n,ids in [(7,figures.REP8_ORDER[:4]),(8,figures.REP8_ORDER[4:])]:
                fig,_=figures.make_plate(ROOT,OUT,g,ROOT/'report/preimplementation/v140/structure_assets',n,ids)
                for ax,cid in zip(fig.axes[::3],ids):
                    self.assertEqual(ax.texts[0].get_text().replace('\n','·'),figures.REP8_META[cid]['reason'])
                plt.close(fig)

    def test_all_rep8_panel_cells_mutation(self):
        self.assertEqual(verify_rep8_table(self.tables,self.records,'test'),[])
        mutations=0
        for ti,(headers,rows) in enumerate(self.tables):
            for ri,row in enumerate(rows):
                for ci,value in enumerate(row):
                    tables=copy.deepcopy(self.tables);tables[ti][1][ri][ci]=value+'CORRUPTED'
                    self.assertTrue(verify_rep8_table(tables,self.records,'mutation'))
                    mutations+=1
        self.assertEqual(mutations,128)

    def test_receptor_swaps_duplicates_missing_panels(self):
        tables=copy.deepcopy(self.tables);tables[1][1][0][1:3]=tables[1][1][0][1:3][::-1]
        self.assertTrue(verify_rep8_table(tables,self.records,'swapped'))
        self.assertTrue(verify_rep8_table(self.tables+[self.tables[0]],self.records,'duplicate'))
        self.assertTrue(verify_rep8_table(self.tables[:2],self.records,'missing'))
        # Legacy parser remains available for preserved historical reports.
        legacy=extract_md_tables(render_legacy_table7_markdown(self.records))
        self.assertEqual(verify_rep8_table(legacy,self.records,'legacy'),[])

    def test_support_table_all_cells(self):
        expected,_=support_tables(ROOT);tables=extract_md_tables('\n'.join(expected.values()))
        self.assertEqual(verify_expected_tables(tables,expected),[])
        table6=extract_md_tables(expected['6'])[0][1]
        self.assertEqual([row[2] for row in table6],['142 (142/0)','359 (359/0)','501 (501/0)'])
        self.assertEqual([row[1] for row in table6],['43 (41/2)','103 (103/0)','146 (144/2)'])
        for ti,(h,rows) in enumerate(tables):
            for ri,row in enumerate(rows):
                for ci,val in enumerate(row):
                    mutated=copy.deepcopy(tables);mutated[ti][1][ri][ci]=val+'WRONG'
                    self.assertTrue(verify_expected_tables(mutated,expected))

    def test_new_scientific_definitions(self):
        wrong=['Low AD는 학습역과 유사하다.','AD는 1512개를 사용했다.',
               '미지정 입체중심은 67종이다.','0.262로 중등도 상관이다.',
               '두 화합물은 모두 외부 보정에서 제외했다.','hERG 민감도 82.2%',
               'PAMPA로 능동수송을 측정한다.','ADMET 모든 수치의 재현을 보장한다.']
        for text in wrong:self.assertTrue(latest_scientific_errors(text),text)
        self.assertFalse(latest_scientific_errors('AD 원입력1513개, 표준화모체1512개. 복수열거183종, 높은 점수차 경고67종. ρ0.262는 낮은 양의 상관.'))

    def test_preserved_path_guards(self):
        for rel in ['experiment/a.tsv','report/final.md','report/versions/v9_v131_draft/x.md','report/figures/new.png']:
            with self.assertRaises(ValueError):guard_output(ROOT/rel,ROOT)
        self.assertEqual(guard_output(OUT/'test.json',ROOT),OUT/'test.json')

    def test_log_approved_baseline_and_bypass(self):
        with tempfile.TemporaryDirectory(dir=OUT) as d:
            d=Path(d);meta=d/'meta.json';log=d/'log.jsonl'
            meta.write_text(json.dumps({'return_code':0,'tokens_reasoning':1,'assistant_variants':['max'],
                                        'model_json':{'id':'solar-pro4','providerID':'upstage','variant':'max'}}))
            def run(tool,inp):
                log.write_text(json.dumps({'type':'tool_use','part':{'tool':tool,'state':{'input':inp}}})+'\n')
                return audit_solar_jsonl(log,meta)
            self.assertTrue(run('read',{'filePath':str(ROOT/'report/versions/v9_v131_draft/final.md')})['pass'])
            self.assertTrue(run('shell',{'command':'python validate_report.py --md new.md > checks.json'})['pass'])
            for tool,inp in [('read',{'path':'report/versions/v8/final.md'}),
                             ('shell',{'command':'python validate_report.py --max-pages=21'}),
                             ('apply_patch',{'patchText':'*** Update File: validate_report.py'}),
                             ('shell',{'command':"Set-Content validate_report.py 'x'"})]:
                self.assertFalse(run(tool,inp)['pass'])
            meta.write_text(json.dumps({'return_code':1,'tokens_reasoning':1,'assistant_variants':['max'],'aborted_by_guardrail':True}))
            self.assertFalse(run('read',{'path':'report/versions/v9_v131_draft/final.md'})['pass'])

    def test_script_integrity_mutation(self):
        self.assertTrue(audit_script_integrity(ROOT,{'skill/bace1-screening-report/scripts/validate_report.py':'0'*64}))

    def test_cli_page_override_is_rejected(self):
        proc=subprocess.run([sys.executable,'-B',str(SCRIPTS/'validate_report.py'),'--repo',str(ROOT),
                             '--md',str(ROOT/'report/versions/v9_v131_draft/final.md'),'--legacy','--max-pages','21'],
                            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=120)
        result=json.loads(proc.stdout)
        self.assertNotEqual(proc.returncode,0)
        self.assertTrue(any(e.startswith('Gate0_TamperAttempt') for e in result['errors']))

    def test_font_mutation_is_rejected(self):
        from docx import Document
        from docx.shared import Pt
        with tempfile.TemporaryDirectory(dir=OUT) as d:
            path=Path(d)/'bad.docx';doc=Document();doc.styles['Normal'].font.size=Pt(10);doc.add_paragraph('Body font mutation');doc.save(str(path))
            self.assertFalse(check_docx_body_font(path)['pass'])

    def test_compact_tables_stay_together_and_tall_tables_flow(self):
        from docx import Document
        from docx.oxml.ns import qn
        from md_to_docx import render_table
        for count,compact in [(3,True),(100,False)]:
            doc=Document()
            render_table(doc,['| 항목 | 설명 |','|---|---|']+
                         [f'| 행 {i} | 값 |' for i in range(count)])
            rows=doc.tables[0].rows
            self.assertIsNotNone(rows[0]._tr.trPr.find(qn('w:tblHeader')))
            for i,row in enumerate(rows[1:]):
                self.assertIsNotNone(row._tr.trPr.find(qn('w:cantSplit')))
                for cell in row.cells:
                    self.assertEqual(cell.paragraphs[0].paragraph_format.keep_with_next,
                                     compact and i<count-1)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--render',action='store_true');a=ap.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(ContractRegression)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    payload={'scope':'component regression, not final report approval','tests_run':result.testsRun,
             'failures':len(result.failures),'errors':len(result.errors),'status':'PASS' if result.wasSuccessful() else 'FAIL'}
    if a.render and result.wasSuccessful():
        fixture,tables=component_fixture()
        proc=subprocess.run([sys.executable,'-B',str(SCRIPTS/'md_to_docx.py'),str(fixture),str(OUT/'components.docx'),'--pdf',str(OUT/'components.pdf')],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=240)
        payload['render']={'returncode':proc.returncode,'stdout':proc.stdout,'stderr':proc.stderr}
        if proc.returncode==0:
            import pymupdf
            dx=extract_docx_tables(OUT/'components.docx')
            expected,_=support_tables(ROOT)
            cell_errors=verify_expected_tables(dx,expected)+verify_rep8_table(dx,load_rep8_ground_truth(ROOT),'DOCX')
            pdf_errors=audit_pdf_table_cells(OUT/'components.pdf',extract_md_tables('\n'.join(tables.values())))
            payload['render'].update({'font':check_docx_body_font(OUT/'components.docx'),'docx_cell_errors':cell_errors,'pdf_cell_errors':pdf_errors})
            with pymupdf.open(str(OUT/'components.pdf')) as pdf:
                all_images=[{'page':i+1,'bbox':list(im['bbox'])} for i,page in enumerate(pdf) for im in page.get_image_info()]
                plates=all_images[-2:]
                dedicated=len(plates)==2 and plates[0]['page']!=plates[1]['page'] and all(sum(i['page']==p['page'] for i in all_images)==1 for p in plates)
                widths=[(p['bbox'][2]-p['bbox'][0])*2.54/72 for p in plates]
                payload['render'].update({'pdf_pages':len(pdf),'embedded_images':len(all_images),'plates_dedicated_pages':dedicated,'plate_widths_cm':widths})
                if len(all_images)!=8 or not dedicated or min(widths)<16:payload['status']='FAIL'
                # A visually changed numeric PDF cell must fail independent source parity.
                hits=[(i,r) for i,page in enumerate(pdf) for r in page.search_for('7.30')]
                if not hits:raise AssertionError('Expected test cell7.30 not found')
                i,r=hits[0];pdf[i].add_redact_annot(r,fill=(1,1,1));pdf[i].apply_redactions();pdf[i].insert_text((r.x0,r.y1-2),'7.31',fontsize=8)
                bad=OUT/'components_bad_cell.pdf';pdf.save(str(bad))
            mutation_detected=bool(audit_pdf_table_cells(bad,extract_md_tables('\n'.join(tables.values()))))
            payload['render']['pdf_cell_mutation_detected']=mutation_detected
            if not mutation_detected:payload['status']='FAIL'
            # Full CLI must return structured audit results for the numeric/panel
            # fixture; missing report narrative is expected, a parser crash is not.
            cli=subprocess.run([sys.executable,'-B',str(SCRIPTS/'validate_report.py'),
                                '--md',str(fixture),'--docx',str(OUT/'components.docx'),'--pdf',str(OUT/'components.pdf'),
                                '--json-out',str(OUT/'components_validator_expected_fail.json')],
                               capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=120)
            try:
                audit=json.loads(cli.stdout)
                supported_ok=(audit['rep8_table_audit']['md_pass'] and audit['rep8_table_audit']['docx_pass']
                              and audit['citation_audit']['pass'] and not audit['support_table_errors']
                              and not audit['ungrounded_numbers_count'])
                payload['render']['full_cli']={'structured_result':True,'status':audit['status'],
                                               'supported_contracts_pass':supported_ok,'errors':audit['errors']}
                if not supported_ok:payload['status']='FAIL'
            except (ValueError,KeyError):
                payload['render']['full_cli']={'structured_result':False,'stderr':cli.stderr}
                payload['status']='FAIL'
            cache=SCRIPTS/'__pycache__'
            cache_before={p.name:sha256(p) for p in cache.glob('*.pyc')}
            independent=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/independent_report_audit.py'),
                                        '--md',str(fixture),'--docx',str(OUT/'components.docx'),'--pdf',str(OUT/'components.pdf')],
                                       capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=120)
            independent_result=json.loads(independent.stdout)
            cache_after={p.name:sha256(p) for p in cache.glob('*.pyc')}
            cache_preserved=cache_before==cache_after
            expected_rejection=(independent.returncode!=0 and any('IncompleteFinalAudit' in e for e in independent_result['errors']))
            payload['render']['independent_cli']={'component_not_final_rejected':expected_rejection,
                                                   'existing_cache_preserved':cache_preserved,
                                                   'validator_structured':independent_result['validator_status']!='ERROR'}
            if not cache_preserved or not expected_rejection or independent_result['validator_status']=='ERROR':payload['status']='FAIL'
            if cell_errors or pdf_errors or not payload['render']['font']['pass']:payload['status']='FAIL'
        else:payload['status']='FAIL'
    (OUT/'regression_result.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(payload,ensure_ascii=True,indent=2));raise SystemExit(0 if payload['status']=='PASS' else 1)


if __name__=='__main__':main()
