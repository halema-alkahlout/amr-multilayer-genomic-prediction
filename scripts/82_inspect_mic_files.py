import pandas as pd

files = [
    "isolates_with_mic.xlsx",
    "isolates_mic_with_elements.xlsx",
    "microbigge (2).tsv"
]

for file in files:

    print("\n==============================")
    print("FILE:", file)
    print("==============================")

    try:

        if file.endswith(".xlsx"):

            df = pd.read_excel(
                file
            )

        else:

            df = pd.read_csv(
                file,
                sep="\t",
                low_memory=False
            )

        print("\nShape:")
        print(df.shape)

        print("\nColumns:")
        print(df.columns.tolist())

        print("\nFirst 5 rows:")
        print(df.head())

    except Exception as e:

        print("ERROR:", e)