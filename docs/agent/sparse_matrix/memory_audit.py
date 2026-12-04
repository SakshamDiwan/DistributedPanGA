"""Read-only re-analysis of saved sweep logs; no jobs or output-file mutations."""
import argparse
from pathlib import Path
import re


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path,help='pga-report-results-order directory')
    args=p.parse_args()
    for ranks in (32,64):
        files=sorted((args.results/'hsapiens90').glob(f'n4-r{ranks}/rep*/merge.err'))
        if len(files)!=3: raise ValueError(f'expected three logs for {ranks} ranks; found {len(files)}')
        rss,allocation={},{}
        for file in files:
            for line in file.read_text().splitlines():
                kv=dict(re.findall(r'(\w+)=(\d+)',line))
                if line.startswith('[pr1-mem]'):
                    if kv.get('reset_ok')!='1': raise ValueError(f'RSS reset failed: {file}')
                    for k,v in kv.items():
                        if k.endswith('_peak_kb'):
                            rss[k]=max(rss.get(k,0),int(v)/2**20)
                if line.startswith('[pr1]'):
                    for k,v in kv.items():
                        if k in ('record_bytes','adapter_bytes','sent_n_bytes','sent_c_bytes',
                                 'recv_n_bytes','recv_c_bytes','sarray_bytes','redist_staging'):
                            allocation[k]=max(allocation.get(k,0),int(v)/2**30)
        print(f'{ranks} ranks, 4 nodes, {len(files)} repeats')
        print('Maximum per-rank stage RSS, GiB:',rss)
        print('Maximum individual logged allocation, GiB:',allocation)
        print('Component maxima need not come from the same rank or repeat.')


if __name__=='__main__': main()
