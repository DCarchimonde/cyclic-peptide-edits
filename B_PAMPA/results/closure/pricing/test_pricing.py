import tempfile, unittest
from pathlib import Path
from cost_audit import load,write,HERE,run
from reprice import FIELDS,price

class Audit(unittest.TestCase):
    def test_fixed_results(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)
            run(HERE/'inputs',path)
            for f in (HERE/'results').glob('*.csv'):
                self.assertEqual(f.read_bytes(),(path/f.name).read_bytes())

    def test_nonuniform_costs_and_guardrails(self):
        master=HERE/'results'/'ledger_template.csv'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'test.csv'
            src=load(master)
            write(p,src)
            with self.assertRaises(ValueError):
                price(p,'schedule','mean',master)
            for r in src:
                r.update({f:'0' for f in FIELDS})
                r.update(evidence_type='schedule',document_key='unit-test-only',assay_CNY='800')
            write(p,src)
            self.assertEqual([float(r['mean_CNY']) for r in price(p,'schedule','mean',master)],
                [2600,3100,3100,3100])
            self.assertEqual([float(r['mean_CNY']) for r in price(p,'schedule','all_deletions',master)],
                [3100,3100,3100,3300])
            for ratio in [3,3.5,4]:
                for r in src:
                    if r['mean_direct']=='1' and r['mean_complete']=='0':
                        r['assay_CNY']=str(800*ratio)
                write(p,src)
                rows=price(p,'schedule','mean',master)
                self.assertEqual(float(rows[2]['total_CNY']-rows[0]['total_CNY']),800*(7-2*ratio))
            with self.assertRaises(ValueError):
                price(p,'invoice','mean',master)
            k=next(r for r in src if r['mean_direct']=='1')
            for v in ['','-0.01','NaN','Infinity','2.015']:
                k['failure_CNY']=v
                write(p,src)
                with self.assertRaises(ValueError):
                    price(p,'schedule','mean',master)

if __name__=='__main__':unittest.main()
