from sklearn.linear_model import LinearRegression
import numpy as np
import pandas as pd

def score_decor(mol_weight, score):
    """
    x = series with weight 
    y = score
    returns np.array of decorreleited scores
    """
    model = LinearRegression()

    if score.isnull().all():
        return np.full(len(mol_weight), np.nan)

    y_numeric = pd.to_numeric(score, errors='coerce')
    if y_numeric.isnull().all():
        return np.full(len(mol_weight), np.nan)

    x = mol_weight.values.reshape(-1, 1)
    y = y_numeric.fillna(y_numeric.mean()).values

    model.fit(x, y)
    y_pred = model.predict(x)
    data_corected = y - y_pred + y.mean()
    return data_corected

