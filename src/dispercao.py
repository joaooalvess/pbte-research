import numpy as np

# o espaço de vetores de onda é contínuo, então podemos discretizá-lo para a análise
Nk = 400

kx_max = 0.10  # Å^-1

# Vetor de onda em Å^-1
kx_angstrom_inv = np.linspace(0, kx_max, Nk)

# Conversão para m^-1 (unidades SI)
kx = kx_angstrom_inv * 1e10

print(f"Primeiro kx: {kx[0]:.3e} m^-1")
print(f"Último kx: {kx[-1]:.3e} m^-1")
print(f"Quantidade de pontos: {len(kx)}")