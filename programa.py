import sys
import numpy as np
import matplotlib.pyplot as plt


""" LEITURA DO FICHEIRO DE DADOS """
def ler_dados(ficheiro):
    # Lê o ficheiro de texto organizado em blocos predefinidos
    blocos_existentes = {"MATERIAL", "SECCAO", "NOS", "ELEMENTOS",
                    "APOIOS", "FORCAS", "ALVO"}
    secoes = {} # Cria um dicionário para os blocos
    secao = None
    with open(ficheiro, encoding="utf-8") as f:
        for linha in f:
            nome=linha.strip().lstrip("*").strip().upper()  # Título de bloco, com * no .txt
            if nome in blocos_existentes:
                secao = nome
                secoes[secao] = []
                continue
            linha=linha.split("#")[0].strip()      # Remove os comentários informativos
            if not linha:
                continue
            if secao is None:
                raise ValueError(f"Linha de dados fora de um bloco: '{linha}'") # Caso seja feita alguma alteração errada ao .txt
            secoes[secao].append(linha.split())
    # Resultado (exemplo): {"MATERIAL": [["aco", "210e9"]], "NOS": [["1", "0.0", "0.0"], ["2", "4.0", "0.0"]], ...}

    dados = {} # Cria o dicionário de dados
    dados["material"] = secoes["MATERIAL"][0][0] 
    dados["E"] = float(secoes["MATERIAL"][0][1])
    dados["A"]=float(secoes["SECCAO"][0][0])

    num_nos = [int(v[0]) for v in secoes["NOS"]] # Cria lista com os indices dos nos
    mapa = {n: i for i, n in enumerate(num_nos)} # Cria dicionário entre nos e os seus indices
    dados["num_nos"] = num_nos
    dados["coord"] = np.array([[float(v[1]), float(v[2])] for v in secoes["NOS"]]) # Cria array com as coordenadas e adiciona

    dados["num_barras"] = [int(v[0]) for v in secoes["ELEMENTOS"]] # Cria lista dos indices das barras e adiciona
    dados["ligacoes"] = np.array([[mapa[int(v[1])], mapa[int(v[2])]] for v in secoes["ELEMENTOS"]]) # Cria array com os pontos que cada barra liga

    ngl = 2 * len(num_nos) # Define número de graus de liberdade
    presos=[]
    for v in secoes["APOIOS"]:
        i=mapa[int(v[0])] # Até aqu apenas se guarda i, a posição interna
        if int(v[1]): # Verdadeiro se for 1 e falso se for 0
            presos.append(2 * i) # Posiçao do x do indice do vetor de deslocamentos
        if int(v[2]):
            presos.append(2 * i + 1) # Posiçao do y do indice do vetor de deslocamentos
    dados["presos"] = presos # Diz quais das posições do vetor de deslocamentos estão impedidas de se mover

    F = np.zeros(ngl) # Vetor inicial de 0's, um por gdl.
    for v in secoes.get("FORCAS", []):
        i = mapa[int(v[0])]
        F[2 * i] += float(v[1]) # Adiciona o valor da forca em x para cada no, += para se o mesmo nó aparecer em duas linhas, as forças somarem-se
        F[2 * i + 1] += float(v[2]) # Adiciona o valor da forca em y para cada no
    dados["F"] = F # Vetor com 0's, exceto nos gdl onde há forças aplicadas

    dados["alvo"] = None # Para caso não exista alvo
    if "ALVO" in secoes:
        v=secoes["ALVO"][0] # Apenas funciona para 1 alvo
        gdl = 2 * mapa[int(v[0])] + (0 if v[1].lower() == "x" else 1)
        dados["alvo"]=(int(v[0]), v[1].lower(), gdl, float(v[2])) # Vai guardar uma unica tupla com (nó, direção, gdl, deslocamento)
    return dados 

""" FUNCOES BASE """
def geometria_da_barra(coord, i, j):
    dx, dy = coord[j] - coord[i] # Sai um par (dx, dy) -> quanto se anda em x e em y do nó i até ao j
    L = np.hypot(dx, dy) # Teorema de pitáguras, para cálculo do comprimento da barra
    cos=dx/L              # Cosseno do ângulo com o eixo x
    sin=dy/L             # Seno do ângulo com o eixo x
    return L, cos, sin # Fornece comprimento e cossenos diretores (c, s) da barra i-j


def matriz_elemento(E, A, L, cos, sin):
    # Matriz de rigidez 4x4 da barra em coordenadas globais (Colunas = os 4 deslocamentos possíveis: ux_i, uy_i, ux_j, uy_j; Linhas = as 4 forças correspondentes: Fx_i, Fy_i, Fx_j, Fy_j)
    return (E * A / L) * np.array([[ cos*cos,  cos*sin, -cos*cos, -cos*sin],
                                   [ cos*sin,  sin*sin, -cos*sin, -sin*sin],
                                   [-cos*cos, -cos*sin,  cos*cos,  cos*sin],
                                   [-cos*sin, -sin*sin,  cos*sin,  sin*sin]])
def gdl_elemento(i, j):
    # Lista de graus de liberdade globais da barra que liga os nós i e j
    return [2*i, 2*i + 1, 2*j, 2*j + 1]

def montar_matriz_K(dados):
    ngl = 2 * len(dados["coord"])
    matriz_k = np.zeros((ngl, ngl))    # Inicializa a matriz com zeros AxB, aonde cada entrada indica: Força em gdl A para deslocar gdl B uma unidade (com os outros parados).
    for i, j in dados["ligacoes"]:     # Ciclo que precorre todas as barras
        L, cos, sin = geometria_da_barra(dados["coord"], i, j) # Calcula L, c e s da barra.
        k_barra = matriz_elemento(dados["E"], dados["A"], L, cos, sin) # Calcula a matriz 4x4 da barra.
        gl = gdl_elemento(i, j) # Obtem as entradas aonde somar k_barra
        matriz_k[np.ix_(gl, gl)] += k_barra # Soma k_barra nas linhas/colunas gl de K (16 posições)
    return matriz_k


""" CONDIÇÕES FRONTEIRA E RESOLUÇÃO """
def resolver(matriz_k, F, presos, u_dados=None): 
    # Objetivo resolver: K.u = F + R
    # Nos gdl livres: sabemos F, R = 0, falta u
    # Nos gdl fixos: sabemos u (= 0), sabemos F e  falta R
    # K já temos
    n = len(F) 
    u = np.zeros(n) # Cria o vetor dos deslocamentos
    if u_dados:
        for gl, val in u_dados.items():
            u[gl] = val # Cria um vetor u que guarda o valor do deslocamento e a posição do gdl referente.
    gl_presos = sorted(presos) # gdl fixos
    gl_livres = [gl for gl in range(n) if gl not in gl_presos] # gdl livres

    K_livres = matriz_k[np.ix_(gl_livres, gl_livres)] # Recorta de K só as linhas e colunas dos gdl livres e cruza as linhas com as colunas
    if np.linalg.matrix_rank(K_livres) < len(gl_livres): # Serve para avisar quando a estrutura não tem solução única 
        raise np.linalg.LinAlgError("K_LL singular: estrutura é um mecanismo "
                                    "ou tem apoios insuficientes.")
    # K[linha][coluna] = força que aparece na linha quando desloco a coluna.
    # K_LR = K[np.ix_(gl_livres, gl_presos)]: cruza deslocamentos dos apoios (colunas) com
    # forças nos gdl livres (linhas). Dado um deslocamento num apoio, dá a força 
    # que isso induz num ponto livre. Aqui u_R = 0, por isso este termo anula-se.
    u[gl_livres]=np.linalg.solve(K_livres, F[gl_livres] - matriz_k[np.ix_(gl_livres, gl_presos)] @ u[gl_presos]) # Para calcular os deslocamentos dos gdl livres, temos de ter em conta as forças queneles são causadas pelos deslocamentos tanto dos gdl livres como dos gdl fixos

    R=np.zeros(n) # Serve para ter onde guardar as reações.
    R[gl_presos]=matriz_k[gl_presos, :] @ u - F[gl_presos] # R_R = K_RL · u_L + K_RR · u_R - F_R; sendo u_R = 0 mas u_L != 0 => R_R = K_RL · u_L - F_R
    return u, R

"""DEFORMAÇÕES, TENSÕES E ESFORÇOS NAS BARRAS"""
# Já temos os deslocamentos de todos os nós. 
# Agora, para cada barra, queremos saber quanto ela esticou ou encurtou.
def tensoes(dados, u):
    resultados = [] # Lista onde se vão guardar os resultados de cada barra.
    # Percorre todas as barras, com os nós i e j de cada uma, vai buscar ao vetor u os deslocamentos de cada barra
    for i, j in dados["ligacoes"]:
        L, cos, sin = geometria_da_barra(dados["coord"], i, j)
        u_barra = u[gdl_elemento(i, j)]
        ext = np.array([-cos, -sin, cos, sin]) @ u_barra / L     # ε = ΔL / L # Calcula o alongamento ΔL e divide por L
        tensao = dados["E"] * ext                       # σ = E ε # Calcula a tensão (lei de Hooke)
        resultados.append((L, ext, tensao, tensao * dados["A"]))  # N = σ A # Calcula o esforço axial
    return resultados

"""APRESENTAÇÃO DE RESULTADOS E VERIFICAÇÃO DO EQUILÍBRIO"""
def relatorio(dados, u, R, barras, titulo):
    ids_n, ids_e = dados["num_nos"], dados["num_barras"]
    linhas = [f"\n{'=' * 64}\n {titulo}\n{'=' * 64}"]

    linhas.append("\nDESLOCAMENTOS NODAIS")
    linhas.append(f"{'Nó':>4}{'ux [mm]':>14}{'uy [mm]':>14}{'|u| [mm]':>14}")
    for k, n in enumerate(ids_n):
        ux, uy = u[2*k] * 1e3, u[2*k + 1] * 1e3
        linhas.append(f"{n:>4}{ux:>14.4f}{uy:>14.4f}{np.hypot(ux, uy):>14.4f}")

    linhas.append("\nREAÇÕES NOS APOIOS")
    linhas.append(f"{'Nó':>4}{'Rx [N]':>14}{'Ry [N]':>14}")
    nos_apoio = sorted({g // 2 for g in dados["presos"]})
    for k in nos_apoio:
        linhas.append(f"{ids_n[k]:>4}{R[2*k]:>14.2f}{R[2*k + 1]:>14.2f}")

    linhas.append("\nESFORÇOS E TENSÕES NAS BARRAS (+ tração / - compressão)")
    linhas.append(f"{'Barra':>6}{'Nós':>8}{'L [m]':>9}{'ε [-]':>13}"
               f"{'σ [MPa]':>11}{'N [N]':>11}   Estado")
    for e, (L, eps, sig, N) in enumerate(barras):
        i, j = dados["ligacoes"][e]
        estado = "tração" if N > 1e-6 else ("compressão" if N < -1e-6 else "-")
        linhas.append(f"{ids_e[e]:>6}{f'{ids_n[i]}-{ids_n[j]}':>8}{L:>9.3f}"
                   f"{eps:>13.4e}{sig / 1e6:>11.3f}{N:>11.1f}   {estado}")

    # Verifica se o cálculo está certo
    # A estrutura está parada. E temos que confirmar isso!
    F_total = dados["F"] + R # Soma, em cada gdl, a carga aplicada e a reação. Fica o vetor das forças externas.
    x, y = dados["coord"][:, 0], dados["coord"][:, 1]
    # Cálculo  dos momentos
    M = np.sum(x * F_total[1::2] - y * F_total[0::2])
    linhas.append(f"\nVerificação do equilíbrio: ΣFx = {F_total[0::2].sum():.2e} N, "
               f"ΣFy = {F_total[1::2].sum():.2e} N, ΣM = {M:.2e} N.m")
    texto = "\n".join(linhas)
    print(texto)
    return texto

    # Verificação do equilíbrio: o somatório das forças (cargas + reações) e dos momentos deve ser zero, ou muito próximo (erro de arredondamento)«
""" CONFIGURAÇÃO DEFORMADA """
def desenhar(dados, u, ficheiro, titulo, escala=None):
    coord = dados["coord"]
    d = u.reshape(-1, 2)
    if escala is None:      # deslocamento máximo ~10 % da maior dimensão
        dim = np.ptp(coord, axis=0).max()
        escala = 0.10 * dim / np.abs(d).max()
    pos_def = coord + escala * d

    fig, ax = plt.subplots(figsize=(8, 5.5))
    for e, (i, j) in enumerate(dados["ligacoes"]):
        ax.plot(*coord[[i, j]].T, "--", color="grey", lw=1,
                label="Indeformada" if e == 0 else None)
        ax.plot(*pos_def[[i, j]].T, "-", color="tab:blue", lw=2,
                label=f"Deformada (escala ×{escala:.0f})" if e == 0 else None)
        xm, ym = coord[[i, j]].mean(axis=0)
        ax.text(xm, ym, str(dados["num_barras"][e]), color="grey", fontsize=8,
                ha="center", va="center",
                bbox=dict(boxstyle="circle,pad=0.15", fc="white", ec="grey", lw=0.5))
    ax.plot(*coord.T, "o", color="grey", ms=5)
    ax.plot(*pos_def.T, "o", color="tab:blue", ms=6)
    for k, n in enumerate(dados["num_nos"]):
        ax.annotate(str(n), pos_def[k], textcoords="offset points", xytext=(6, 6),
                    color="tab:blue", fontweight="bold")
    apoios = sorted({g // 2 for g in dados["presos"]})
    ax.plot(*coord[apoios].T, "^", color="black", ms=11, label="Apoios")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(titulo)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(ficheiro, dpi=200)
    plt.close(fig)


""" FORÇA NUM GDL PARA OBTER UM DESLOCAMENTO-ALVO """
def forca_para_deslocamento(matriz_k, dados, u0, alvo): 
    _, _, g, u_alvo = alvo # Identificar o deslocamento pretendido
    F_unit = np.zeros_like(dados["F"]) # Criar um vetor de forças unitárias
    F_unit[g] = 1.0
    u_unit, _ = resolver(matriz_k, F_unit, dados["presos"]) # Resolver a estrutura tendo em conta essa força unitária
    f = u_unit[g] # f: o deslocamento por cada 1 N aplicado num ponto.
    Q = (u_alvo - u0[g]) / f # Força adicional necessária para atingir o deslocamento-alvo
    return Q, f # Devolve a flexibilidade(f) e o Q

""" PROGRAMA PRINCIPAL """
def main(ficheiro="dados_1_11.txt"):
    dados = ler_dados(ficheiro)
    print(f"Ficheiro: {ficheiro} | {len(dados['coord'])} nós, "
          f"{len(dados['ligacoes'])} barras | {dados['material']}: "
          f"E = {dados['E'] / 1e9:.2f} GPa, A = {dados['A'] * 1e6:.1f} mm²")

    matriz_k = montar_matriz_K(dados)

    # Parte 1
    u, R = resolver(matriz_k, dados["F"], dados["presos"])
    barras = tensoes(dados, u)
    texto = relatorio(dados, u, R, barras, "PARTE 1 - Cargas F e P")
    desenhar(dados, u, "deformada_parte1.png", "Configuração deformada - Parte 1")

    # Parte 2
    if dados["alvo"]:
        no, direcao, g, u_alvo = dados["alvo"]
        Q, f = forca_para_deslocamento(matriz_k, dados, u, dados["alvo"])
        txt_p2 = [f"\n{'=' * 64}\n PARTE 2 - Força em {direcao} no nó {no} "
              f"para u{direcao} = {u_alvo * 1e3:.3f} mm\n{'=' * 64}",
              f"Deslocamento só com F e P : u{direcao}({no}) = {u[g] * 1e3:.4f} mm",
              f"Flexibilidade f           : {f * 1e3:.6f} mm/N",
              f"Força necessária Q        : {Q:.2f} N  "
              f"({'para cima' if Q > 0 else 'para baixo'})"]
        print("\n".join(txt_p2))

        # análise completa com Q aplicada
        dados_p2 = dict(dados)
        dados_p2["F"] = dados["F"].copy()
        dados_p2["F"][g] += Q
        u2, R2 = resolver(matriz_k, dados_p2["F"], dados["presos"])
        txt_p2.append(relatorio(dados_p2, u2, R2, tensoes(dados_p2, u2),
                            f"PARTE 2 - Cargas F, P e Q = {Q:.2f} N no nó {no}"))
        desenhar(dados_p2, u2, "deformada_parte2.png",
                 "Configuração deformada - Parte 2")

        # verificação independente: impor o deslocamento como condição fronteira
        presos_ver = dados["presos"] + [g]
        u_ver, R_ver = resolver(matriz_k, dados["F"], presos_ver, {g: u_alvo})
        txt_p2.append(f"\nVerificação (deslocamento imposto como condição fronteira): "
                  f"reação no gdl = {R_ver[g]:.2f} N  (deve ser igual a Q)")
        print(txt_p2[-1])
        texto += "\n".join(txt_p2)

    with open("resultados.txt", "w", encoding="utf-8") as f:
        f.write(texto + "\n")
    print("\nResultados gravados em resultados.txt; figuras em deformada_parte*.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "dados_1_11.txt")