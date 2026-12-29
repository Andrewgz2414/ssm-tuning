# Install

The SSM is not in a pyRTE-RRTMGP release yet. These steps install pyRTE-RRTMGP from the commit used for the results of
this repository, and then this package. They need [conda](https://github.com/conda-forge/miniforge) (miniforge
recommended).

**1. Download the repository.**

```bash
git clone https://github.com/Andrewgz2414/ssm-tuning.git
cd ssm-tuning
```

**2. Create the environment.** It includes the compilers and the `rte_rrtmgp` library for step 3.

```bash
conda env create -f environment.yml
conda activate ssm-tuning
```

**3. Install pyRTE-RRTMGP with the SSM.** This compiles a small C++ extension.

```bash
python -m pip install --no-build-isolation --no-cache-dir "pyrte_rrtmgp @ git+https://github.com/Andrewgz2414/pyRTE-RRTMGP@91dddf02554e189b11b46cc163e25b29eb2debd5"
```

**4. Install this package.**

```bash
python -m pip install -e .
```

**5. Check the installation.** The first run downloads the RRTMGP data (about 100 MB). The tests then take a few seconds
and compare the installation with a stored run.

```bash
pytest
```

The installation works if all tests pass. The next step is the [quick start](QUICKSTART.md).
