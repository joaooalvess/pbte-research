import numpy as np

from scipy.sparse.linalg import eigsh
from scipy.sparse import lil_matrix


# Constantes físicas
h_bar = 1.054571817e-34
m_e = 9.1093837e-31

# Geometria transversal
Ly = 12e-9
Lz = 12e-9

# aqui vamos transformar esse cálculo numa função, para podermos variar os parâmetros de discretização e analisar
# os diferentes custos computacionais e a convergência do método numérico utilizado, nesse caso, os parâmtros Ny e Nz

def calcular_estados_transversais(Ny, Nz):

    # Discretização
    N = Ny * Nz

    dy = Ly/(Ny+1)
    dz = Lz/(Nz+1)

    resultados = {}

    # Massas efetivas dos vales
    vales = {
        "transversal": {
            "mx": 0.024 * m_e,
            "my": 0.168 * m_e,
            "mz": 0.034 * m_e,
            "nv": 2
        },

        "longitudinal": {
            "mx": 0.168 * m_e,
            "my": 0.024 * m_e,
            "mz": 0.034 * m_e,
            "nv": 2
        }
    }

    for nome, massas in vales.items():

        m_x = massas["mx"]
        m_y = massas["my"]
        m_z = massas["mz"]

        alfa_y = (h_bar)**2/((2*m_y)*(dy)**2)
        alfa_z = (h_bar)**2/((2*m_z)*(dz)**2)

        H = lil_matrix((N, N), dtype=np.float64) # aqui introduzimos uma matriz esparsa para representar a hamiltoniana
                                                 # uma vez que temos muitos elementos nulos 

        # preenche a hamiltoniana 

        for i in range(Nz):
            for j in range(Ny):
                p = i*Ny + j
                H[p,p] = 2*alfa_y + 2*alfa_z # diagonal 

                # conexões verticais
                if i > 0:
                    H[p, p-Ny] = -1*alfa_z
                if i < Nz-1:
                    H[p, p+Ny] = -1*alfa_z

                # conexões horizontais
                if j > 0:
                    H[p, p-1] = -1*alfa_y
                if j < Ny-1:
                    H[p, p+1] = -alfa_y

        H = H.tocsr() # aqui deixamos a matriz pronta para operações

        # verificacao se a matriz é simétrica
        # if not np.allclose(H, H.T):
            # raise ValueError(f"Hamiltoniana não simétrica para o vale {nome}")

        # autovalores (autoenergias)
        # autoenergias, autoestados = np.linalg.eigh(H)

        autoenergias, autoestados = eigsh(
            H,
            k=10,
            which="SA"
        )

        ordem = np.argsort(autoenergias)

        autoenergias = autoenergias[ordem]
        autoestados = autoestados[:, ordem]

        resultados[nome] = {
        "energias_perp": autoenergias.copy(),
        "mx": m_x,
        "my": m_y,
        "mz": m_z,
        "nv": massas["nv"]
        }

    return resultados

if __name__ == "__main__":
    resultados = calcular_estados_transversais(50,50)