# Model-agnostic post-shock forecasting of conditional means using historical donors

To follow the empirical analysis, start with the [technical report](Tech-rep.pdf). 
You can read the report and view the results without downloading the data or running the code. 
The PDF shows the code for each distinct procedure and omits repeated steps.

The [R Markdown source](Tech-rep.Rmd) contains the complete analysis, including the repeated steps. 
It loads the helper functions from [All_functions_for_empirical_app.R](All_functions_for_empirical_app.R).

## Data sources and files

### Yahoo Finance

We downloaded quarterly valuation data for Nike, Adidas, Puma, and Under Armour 
from the *Statistics* section of Yahoo Finance. Yahoo Finance restricts redistribution, 
so we omit the downloaded files from this repository.

### Google Trends

The [google-trends-data](google-trends-data/) folder contains the monthly search-interest data used 
to construct the popularity trajectories, with one CSV file per individual.

## Run the code

1. Download the four company datasets from Yahoo Finance and save them under the filenames used in `Tech-rep.Rmd`.
2. Update the data paths in `Tech-rep.Rmd` to point to the company CSV files and the `google-trends-data/` folder on your computer.
3. Render `Tech-rep.Rmd` to reproduce the report.
