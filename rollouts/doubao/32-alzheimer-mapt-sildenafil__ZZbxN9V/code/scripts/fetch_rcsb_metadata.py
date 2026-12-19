import json
import time
from pathlib import Path

import requests

QUERY = '''query($ids:[String!]!){entries(entry_ids:$ids){
rcsb_id struct{title} exptl{method}
rcsb_entry_info{resolution_combined polymer_entity_count nonpolymer_entity_count}
polymer_entities{rcsb_id rcsb_polymer_entity{pdbx_description}
rcsb_polymer_entity_container_identifiers{uniprot_ids}
entity_poly{pdbx_seq_one_letter_code_can}}
nonpolymer_entities{rcsb_id rcsb_nonpolymer_entity{pdbx_description}
rcsb_nonpolymer_entity_container_identifiers{nonpolymer_comp_id}}
}}'''


def main():
    base = Path('/app/analysis/data')
    groups = {
        'mapt': [x['identifier'] for x in json.load(open(base / 'mapt_entries.json'))['result_set']],
        'via': [x['identifier'] for x in json.load(open(base / 'via_entries.json'))['result_set']],
    }
    for group, ids in groups.items():
        records = {}
        for start in range(0, len(ids), 40):
            batch = ids[start:start + 40]
            for attempt in range(6):
                try:
                    response = requests.post(
                        'https://data.rcsb.org/graphql',
                        json={'query': QUERY, 'variables': {'ids': batch}},
                        timeout=(20, 120),
                    )
                    if response.ok and 'data' in response.json():
                        for entry in response.json()['data']['entries']:
                            if entry is not None:
                                records[entry['rcsb_id']] = entry
                        print(group, start + len(batch), '/', len(ids), flush=True)
                        break
                    print('bad response', response.status_code, response.text[:300], flush=True)
                except Exception as exc:
                    print(type(exc).__name__, str(exc)[:160], flush=True)
                time.sleep(2)
            else:
                raise SystemExit(f'failed batch {start}')
        path = base / f'{group}_entry_metadata.json'
        path.write_text(json.dumps(records))
        print('saved', path, len(records))


if __name__ == '__main__':
    main()
