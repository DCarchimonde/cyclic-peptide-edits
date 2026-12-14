"""Confirm article locations for a manual full-text adjudication. Supply a local PDF."""
import argparse
import json
import re
import subprocess
import unicodedata
from pathlib import Path


def check(path):
    def page(n):
        text=subprocess.check_output(['pdftotext','-raw','-f',str(n),'-l',str(n),str(path),'-']).decode()
        return ' '.join(unicodedata.normalize('NFKC',text).lower().split())
    p1,p5,p7=map(page,[1,5,7])
    assert 'multiple n-methylation on intestinal permeability' in p1 and '54' in p1
    assert 'none of the tested peptides was found to permeate the pampa' in p5
    assert 'screening resulted in no transport' in p7
    assert re.search(r'table 1\. permeability coefficients of tested markers',p7)
    markers=['griseofulvin','testosterone','antipyrine','acyclovir','atenolol','metformin','amoxycilin']
    assert all(name in p7 for name in markers)
    return dict(doi='10.1021/mp1003306',pages=[483,485],library_size=54,
                table_1_marker_count=len(markers),quantitative_peptide_menus=0,
                basis='Manual reading of results, discussion and Table 1. Peptide PAMPA transport was undetected.')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('pdf',type=Path)
    print(json.dumps(check(ap.parse_args().pdf),indent=2))
