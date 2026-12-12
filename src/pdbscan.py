import requests
import json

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
}
for g, a in u.items():
    q = {
        'query': {
            'type': 'group',
            'logical_operator': 'and',
            'nodes': [
                {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession', 'operator': 'exact_match', 'value': a}},
                {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id', 'operator': 'exists'}},
                {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_entry_info.resolution_combined', 'operator': 'less', 'value': 3.0}},
                {'type': 'terminal', 'service': 'text', 'parameters': {'attribute': 'rcsb_entry_info.experimental_method', 'operator': 'exact_match', 'value': 'X-RAY DIFFRACTION'}},
            ],
        },
        'return_type': 'entry',
        'request_options': {'paginate': {'start': 0, 'rows': 20}, 'results_verbosity': 'compact', 'sort': [{'sort_by': 'rcsb_entry_info.resolution_combined', 'direction': 'asc'}]},
    }
    try:
        r = requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=40)
        j = r.json()
        ids = [x['identifier'] for x in j.get('result_set', [])]
        print(g, a, r.status_code, ids)
    except Exception as e:
        print(g, 'ERR', e)
