# Code for the paper "A study on the relevance of the cost function in quantum protein structure prediction" 

**Authors:** Mathieu Roget, Cedric Damour, Jingbo Wang and Frederic Cadet

**Article link:**

## 1. Database

The file `database.db` is a sqlite database containing all our results. It is composed of 

- Table `PDB`: Each entry has a unique id PDB+chain (i.e. entry with id `5VBCD` contains information about the chain `D` of the PDB file `5VBC.pdb`)
- Table `Stride`: Associate to each unique id secondary structure information obtained using stride.
- Table `CalphaCoords`: Associate to each unique id the 3D coordinates of its $C_\alpha$ atoms.
- Table `Sequences`: Associate to each unique sequence the list of unique ids matching this sequence and the representative id for this sequence.
- Table `CostFunctions`: Contain the lua code of the two cost functions studied.
- Table `CalculatedStats`: Associate to each unique id the calculation results.

The database can be accessed using sqlite or a dedicated software such as DB4S (https://sqlitebrowser.org/).



## 2. Reproducing the figures

The file `figures.ipynb` fetch results from the database and produce the figures used in the paper. If you wish to execute this notebook locally, it is recommended to use uv if installed:

```
uv run --with jupyter jupyter lab
```

This command runs a jupyter lab in the uv environment. It ensures that all necessary packages are installed without touching your global python installation.



## 3. Reproducing the results

The file `main.py` can be used to produce one batch of simulations and store it in the database. Usage of uv to run that file is recommended. You can access help using `uv run main.py -h` to have the list of all arguments. Results will be recorder in the database. To calculate statistics for all entries with the contact energy cost function and 4 orders of interactions, you can run:

```
uv run main.py -v --cost "CE" --interaction-order 4
```

**Warning:** This code will execute heavy calculations in parallel. This might significantly slow down your computer for a while.



## 4. Monte-Carlo validation

In this work, the rank correlation coefficient is estimated for large instances over 10000 random samples. To estimate the accuracy of this method, the code `mc-validation.py`  was used. It takes one instance of each size at random and performs the estimation 100 times. The amplitude of the 95% confidence interval is then displayed. This amplitude average at approximately 0.05, which is accurate enough (for estimations between -0.4 and 0.8) to make conclusions in the paper. The figures with the confidence interval amplitude can be reproduced by using :

```
uv run mc-validation.py -v
```

![mc-validation](mc-validation.png)