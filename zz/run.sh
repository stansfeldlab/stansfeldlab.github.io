pip install -q pyarrow pandas
curl -fsSL --retry 3 -o r.parquet https://github.com/stansfeldlab/stansfeldlab.github.io/releases/download/memprotmd-residues/memprotmd-residues.parquet
python3 zz/depthscale.py
