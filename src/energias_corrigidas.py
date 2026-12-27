import numpy as np
from dispercao import energia_newton, E_g, e_charge
from geometria_fio import resultados, h_bar

# no dispersao.py, calculamos o valor corrigido individualmente
# agora vamos percorrer inicialmente apenas a primeira linha e varias k_x, ou seja, andar ao longo do fio
# depois vamos percorrer toda a matriz de subbandas

for nome, dados in resultados.items():

    E_lambda_zero = dados["E_lambda"][0, :] # subbanda 0, fundamental

    E_zero = np.empty_like(E_lambda_zero)

    for j, energia_ref in enumerate(E_lambda_zero):

        E_zero[j] = energia_newton(E_g, energia_ref)

    resultados[nome]["E_fundamental"] = E_zero/e_charge*1e3

    print(resultados[nome]["E_fundamental"])

