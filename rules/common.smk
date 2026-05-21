import pandas as pd

samples_df = pd.read_csv(config["samples"], sep="\t", index_col="sample_id")
SAMPLES = samples_df.index.tolist()


def get_fastq(wildcards):
    return samples_df.loc[wildcards.sample, "fastq"]
