import time
import requests

u = {'TMPRSS4': 'Q9NRS4', 'CTSE': 'P14091', 'MMP7': 'P09237', 'CEACAM6': 'P40199', 'SLC6A14': 'Q9UN76', 'ITGA2': 'P17301', 'MST1R': 'Q04912', 'ANXA2': 'P07355', 'S100P': 'P25815', 'CEACAM5': 'P06731', 'LGALS3': 'P17931', 'TMPRSS2': 'O15393', 'PRSS1': 'P07477', 'CTSB': 'P07858', 'CTSD': 'P07339'}
h = {'User-Agent': 'OncoCure/1.0 (research)', 'Content-Type': 'application/json'}
s = requests.Session()
s.headers.update(h)
for g, a in u.items():
    q = {'query': {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession', 'operator': 'exact_match', 'value': a}}, 'return_type': 'entry', 'request_options': {'paginate': {'start': 0, 'rows': 100}, 'results_verbosity': 'compact'}}
    try:
        r = s.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=50)
        if r.status_code != 200:
            print(g, 'HTTP', r.status_code, flush=True)
            continue
        ids = r.json().get('result_set', [])
        good = []
        for i in ids:
            e = s.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}', timeout=40).json()
            ei = e.get('rcsb_entry_info', {})
            ci = e.get('rcsb_entry_container_identifiers', {})
            lig = ei.get('nonpolymer_bound_components', [])
            if ei.get('experimental_method') == 'X-ray' and lig:
                res = (ei.get('resolution_combined') or [9])[0]
                if res and res <= 2.8:
                    good.append((i, round(res, 2), ','.join(lig)))
            time.sleep(0.03)
        good.sort(key=lambda x: x[1])
        print(g, a, len(ids), good[:12], flush=True)
    except Exception as ex:
        print(g, 'ERR', ex, flush=True)
