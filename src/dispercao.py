import numpy as np
from geometria_fio import resultados, h_bar, m_e, m_x

E_g = 190e-3*m_e
e_charge = 1.602176634e-19

# o espaço de vetores de onda é contínuo, então podemos discretizá-lo para a análise
Nk = 400

kx_max = 0.10  # Å^-1

# Vetor de onda em Å^-1
kx_angstrom_inv = np.linspace(0, kx_max, Nk)

# Conversão para m^-1 (unidades SI)
kx = kx_angstrom_inv * 1e10

# vamos implementar a energia lambda auxiliar, que soma, sem a correção parabólica, 
# a energia transversal com a energia cinética longitudinal

for nome, massas in resultados.items():
    m_x = massas["mx"]
    m_y = massas["my"]
    m_z = massas["mz"]

    # energia cinética longitudinal
    E_cin_longitudinal = (h_bar**2 * kx**2) / (2 * m_x)

    # energia lambda auxiliar
    E_lambda = np.zeros((len(massas["energias_perp"]), Nk))

    for n, E_perp in enumerate(massas["energias_perp"]):
        E_lambda[n, :] = E_perp + E_cin_longitudinal

    resultados[nome]["E_lambda"] = E_lambda

E_lambda_transversal = resultados["transversal"]["E_lambda"]

E_lambda_longitudinal = resultados["longitudinal"]["E_lambda"]

for nome, dados in resultados.items():

    E_lambda = dados["E_lambda"]

    print(f"\nVale: {nome}")
    print("Dimensões:", E_lambda.shape)

    print("Energia inicial:",
          E_lambda[0, 0] / e_charge * 1e3, "meV")

    print("Energia final:",
          E_lambda[0, -1] / e_charge * 1e3, "meV")