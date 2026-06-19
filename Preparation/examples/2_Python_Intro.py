# Script 2: Python intro (Python port of 2_R_Intro.R)

# A line starting with a # is a comment and will not be executed by Python

# Two packages are used throughout: numpy (numerical arrays) and pandas (data frames)
import numpy as np
import pandas as pd

# Run the next line to set a variable x. In an editor (e.g. VS Code / Spyder)
# a line or selection is usually run with Shift-Enter or F9.
x = 1
# See the value of x
print(x)
# All variables in Python have a type
print(type(x))
# To read the help of a function or type
help(int)
# In Jupyter/IPython the help can also be searched, e.g. with "?np.mean"

# Create an array of floating point values of length 100 (analog of numeric(100))
x = np.zeros(100)
print(x)
# Other basic types
print(type(1), type(1.0), type(True), type("a"))

# Combine elements into a list or a numpy array (analog of c())
print([1, 4.2, -8])
print(np.array([1, 4.2, -8]))
print(["this", "is", "a", "vector", "or", "array", "of", "strings"])
# Join them into one string (analog of paste)
print(" ".join(["this", "is", "a", "single", "string", "element"]))
# An integer sequence (analog of 1:10)
print(np.arange(1, 11))
# A sequence (analog of seq(-2, 2, by=0.1))
print(np.arange(-2, 2.0001, 0.1))

# The usual way of handling a data set is a pandas DataFrame, which is
# simply like a table in a spreadsheet program, i.e. a two-dimensional matrix
# Make a DataFrame with three columns
X = pd.DataFrame({"t": np.arange(1, 11),
                  "y1": np.linspace(1, 0, 10),
                  "y2": np.linspace(-2, 5, 10)})
print(type(X))
# The entire DataFrame
print(X)
# The first rows
print(X.head())
# The last rows
print(X.tail())
# The columns have names
print(X.columns.tolist())
# The columns have different types ('t' is integer, the others float). Analog of str()
print(X.dtypes)
print(X.info())
# Access one column
print(X["y1"])
# In an editor try auto-completion, type "X." and press "tab"

# Take a subset of the columns
print(X[["t", "y2"]])
# Take the two first columns
print(X.iloc[:, [0, 1]])
# Take all but the y1 and y2 columns (drop removes columns)
print(X.drop(columns=["y1", "y2"]))
# Take row 4 to 8 (Python is 0-based, so rows with index 3..7)
print(X.iloc[3:8])
# Index with a True/False statement
print(X["y1"] < 0.5)
print(X[X["y1"] < 0.5])

# Operations are element wise
print(np.sqrt(X[["y1", "y2"]] * X[["y1", "y2"]]))
# Matrix operations use "@" and the transpose is ".T"
M = X[["y1", "y2"]].to_numpy()
print(M @ M.T)
