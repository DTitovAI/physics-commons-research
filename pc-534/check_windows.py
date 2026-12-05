"""Match both Figure 3 shear-rate windows and the original calibration input bytes."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile


def rates(data, separator):
    selected = data.splitlines()[2000:6001]
    if len(selected) != 4001:
        raise ValueError('Expected 4,001 rows in each zero-based window')
    return [int((Decimal(row.decode('ascii').split(separator)[2]) * 10**6)
                .to_integral_value(rounding=ROUND_HALF_UP)) for row in selected]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figure3', type=Path)
    parser.add_argument('observations', type=Path)
    args = parser.parse_args()
    observations = json.loads(args.observations.read_text())
    with ZipFile(args.figure3) as archive:
        for key, tag, load in [('calibration', '4.775', 4774644),
                               ('held_out', '7.162', 7161965)]:
            name = f'av_{tag}_180315_cso_sbHeavy_47%_1'
            measured = rates(archive.read(f'Data/cs50glyc/{name}.txt'), None)
            plotted = rates(archive.read(f'Plotting/{name}.csv'), ',')
            sample = {'load_micro_pa': load, 'shear_rate_micro_per_s': measured}
            if sample != observations[key] or plotted != measured:
                raise ValueError(f'Mismatch in {key}')
            print(f'{key}: 4001 rates agree in the raw, plotting and benchmark files')
            if key == 'calibration':
                raw = (json.dumps(sample, separators=(',', ':')) + '\n').encode('utf-8')
                digest = sha256(raw).hexdigest()
                if digest != '4ad21025819ea8a3a59aeb31dc52b2a6c92dc762144e0a82f49a620aa34be89f':
                    raise ValueError('Calibration input bytes differ from the selection record')
                print('calibration-only SHA-256', digest)


if __name__ == '__main__':
    main()
