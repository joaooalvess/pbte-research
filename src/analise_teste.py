from geometria_fio import calcular_estados_transversais
import time

e_charge = 1.602176634e-19

for j in [30,50,70]:

    print(f"\nMalha:{j}x{j}\n")

    inicio = time.perf_counter()

    resultados = calcular_estados_transversais(j, j)

    fim = time.perf_counter()

    tempo = fim - inicio

    print(f"Tempo para a malha {j}x{j}: {tempo:.6f} s")

    for nome, dados in resultados.items():

        print(f"\nVale: {nome}")

        for n in range(10):
            print(dados["energias_perp"][n]/(e_charge*1e-3),"meV")

# diferença entre as malhas 30x30 e 50x50

