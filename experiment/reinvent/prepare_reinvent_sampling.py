import csv
from pathlib import Path

R=Path(__file__).resolve().parents[2]
E=R/'experiment'
work=E/'reinvent'
seeds=[]
with (E/'top_candidates_summary.csv').open(encoding='utf-8-sig',newline='') as f:
    for row in csv.DictReader(f):
        if row['ID'] in {'105764','142376','191285'}:
            seeds.append((row['ID'],row['canonical_smiles']))
assert len(seeds)==3 and [x[0] for x in seeds]==['105764','142376','191285']
(work/'reinvent_seeds.smi').write_text(''.join(f'{s}\t{id}\n' for id,s in seeds),encoding='utf-8')
prior=(work/'pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior').as_posix()
smiles=(work/'reinvent_seeds.smi').as_posix()
out=(work/'reinvent_sampling_raw.csv').as_posix()
config=f'''run_type = "sampling"
device = "cpu"
json_out_config = "reinvent_sampling_config.json"

[parameters]
model_file = "{prior}"
smiles_file = "{smiles}"
sample_strategy = "multinomial"
temperature = 1.0
output_file = "{out}"
num_smiles = 400
unique_molecules = false
randomize_smiles = true
'''
(work/'reinvent_sampling.toml').write_text(config,encoding='utf-8')
print('seeds',[(x[0],x[1]) for x in seeds]); print('config',work/'reinvent_sampling.toml')
