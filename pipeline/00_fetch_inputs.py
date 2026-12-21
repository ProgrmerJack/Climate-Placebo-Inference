"""Download the inputs whose licences do not allow redistribution in the Zenodo record:
Callahan & Mankin replication data (GitHub), HadISST (Met Office) and the Berkeley Earth global summary.
All other inputs are in the record (version 2).
"""

import os, sys, subprocess, urllib.request, gzip, shutil

sys.path.insert(
    0, os.environ.get('CPI_ROOT') or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
)
from paths import RAW

obs = os.path.join(RAW, 'observations')
os.makedirs(obs, exist_ok=True)


def get(url, dst):
    if os.path.exists(dst):
        print('exists', dst)
        return
    print('downloading', url)
    urllib.request.urlretrieve(url, dst)


get(
    'https://berkeley-earth-temperature.s3.us-west-1.amazonaws.com/Global/Land_and_Ocean_summary.txt',
    os.path.join(obs, 'BerkeleyEarth_Land_and_Ocean_summary.txt'),
)
gz = os.path.join(obs, 'HadISST_sst.nc.gz')
if not os.path.exists(os.path.join(obs, 'HadISST_sst.nc')):
    get('https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz', gz)
    with gzip.open(gz) as fi, open(os.path.join(obs, 'HadISST_sst.nc'), 'wb') as fo:
        shutil.copyfileobj(fi, fo)
    os.remove(gz)
cm = os.path.join(RAW, 'callahan_mankin')
if not os.path.exists(os.path.join(cm, 'Panel')):
    tmp = os.path.join(RAW, '_cm_repo')
    subprocess.run(
        ['git', 'clone', '--depth', '1', 'https://github.com/ccallahan45/CallahanMankin_ENSOEconomics', tmp], check=True
    )
    shutil.copytree(os.path.join(tmp, 'Data'), cm, dirs_exist_ok=True)
    shutil.rmtree(tmp)
print('inputs ready in', RAW)
