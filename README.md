# BinFRM: Binary Functional Regression Model for Mixture Screening

This package implements the method described in the paper:
*Rapid Screening of Environmental Mixtures for Binary Health Outcomes: A Computationally Efficient Functional Regression Approach*.

## Installation

You can install the development version from GitHub:

```r
# install.packages("devtools")
devtools::install_github("1415192128peng/BinFRM")'''
## Example
Here is a basic example of how to use the package:
library(BinFRM)

# 1. Prepare your data
# Assuming 'df' is your dataframe containing:
# - A binary outcome variable (e.g., "Obesity")
# - Mixture exposure variables (e.g., "PCB1", "PCB2")
# - Covariates (e.g., "Age", "Gender")

# 2. Run the model
# res <- BinFRM(
#   data = df, 
#   y_char = "Obesity", 
#   x_chars = c("PCB1", "PCB2"), 
#   z_chars = c("Age", "Gender"),
#   n_perm = 1000
# )

# 3. View results
# print(res$p_value)
