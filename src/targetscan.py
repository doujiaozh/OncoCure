import requests
import pandas as pd

u = {
    'TMPRSS4': 'Q9NRS4',
    'CTSE': 'P14091',
    'MMP7': 'P09237',
    'CEACAM6': 'P40199',
    'SLC6A14': 'Q9UN76',
    'LAMC2': 'Q13753',
    'ITGA2': 'P17301',
    'MST1R': 'Q04912',
    'ANXA2': 'P07355',
    'S100P': 'P25815',
    'CEACAM5': 'P06731',
    'LGALS3': 'P17931',
    'CTSB': 'P07858',
    'CTSD': 'P07339',
    'EGFR': 'P00533',
}
d = pd.read_csv('out/deg.csv')
for g in u:
    r = d[d.gene == g]
    if len(r):
        x = r.iloc[0]
        print(g, 'rank', int(r.index[0]) + 1, 'fc', round(x.log2fc, 3), 'q', x.q)
    else:
        print(g, 'absent')
print('---PDB---')
for g, a in u.items():
    q = {'query': {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession', 'operator': 'exact_match', 'value': a}}, 'return_type': 'entry', 'request_options': {'paginate': {'start': 0, 'rows': 50}, 'results_verbosity': 'compact'}}
    try:
        j = requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=30).json()
        ids = [x['identifier'] for x in j.get('result_set', [])]
        good = []
        for i in ids[:30]:
            e = requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}', timeout=30).json()
            ei = e.get('rcsb_entry_info', {})
            if ei.get('experimental_method') == 'X-RAY DIFFRACTION' and ei.get('nonpolymer_entity_count', 0) > 0:
                res = ei.get('resolution_combined', [9])[0]
                if res and res <= 2.8:
                    good.append((i, round(res, 2), ei.get('nonpolymer_entity_count')))
        print(g, a, len(ids), good[:12])
    except Exception as ex:
        print(g, 'ERR', ex)
