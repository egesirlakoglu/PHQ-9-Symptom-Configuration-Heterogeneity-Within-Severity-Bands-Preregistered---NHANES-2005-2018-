# PHQ-9 Symptom-Configuration Heterogeneity Within Severity Bands (NHANES 2005–2018 Preregistered Analysis)

Preregistration: https://doi.org/10.17605/OSF.IO/ZJ4QY

This project contains the analysis code and outputs. The whole project is reproducible with one script, and it generates all outputs without needing you to do anything else besides installing the requirements. It is also easy to check the results and compare them to ensure reproducibility. You do not need to download the data. The script pulls the data from CDC and analyses it without saving it locally.

Python version used: 3.15.2
Libraries: see requirements.txt

First, install the requirements with:

    python -m pip install -r requirements.txt

Then, run the code with:

    python analysis.py

This can take a while (1-2 minutes). After that, the result tables will be saved as CSV files.

## Output files

Running the script will generate all result tables as CSV files. If needed, there are some additional notes:

1- In the band_results.csv file, rarefaction columns are empty for the severe band because n = 338 is below m = 500, so rarefaction is not estimable.

2- For the item_missingness files, 7 means refused, 9 means don't know and the unnamed last column means missing. The denominator is 40,496 adults with a DPQ record.

3- inc_vs_exc_*.csv -> True = included, False = excluded