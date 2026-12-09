# Etapa 05 — Landau–Gonek, energia discreta e conjuntos excepcionais

09/12/2026. Continuação das etapas 03–04. Derivação em texto, sem certificação Lean. Não é demonstração de Legendre, nem reivindicação de originalidade. A conexão com os primos assume RH; a estimativa de energia das ordenadas usa somente a contagem clássica de zeros, inclusive multiplicidades.

## 1. Diagnóstico de Landau–Gonek

Referência primária: S. M. Gonek, A Formula of Landau and Mean Values of zeta(s), Teorema 1, equação (3), pp. 92–93.
https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/8-landau-form.pdf
Também Durkan, Hughes e Pearce-Crump, Generalisations of the Landau–Gonek Theorem and Applications to Mean Values of Zeta, Teorema 2: https://arxiv.org/abs/2601.18025

Fixe a=n(n+1), n>=2. Como n e n+1 são coprimos e maiores que 1, a não é potência de primo e Lambda(a)=0. A fórmula não uniforme de Landau, com a fixo, fornece soma sobre a^rho de ordem O_a(log T). Não se pode trocar os limites e fazê-la uniforme em n.

A versão uniforme de Gonek fornece

    sum_{0<gamma<=T} a^rho
      = -T Lambda(a)/(2 pi)
        + O(a log(2a) loglog(3a) + a log(2T))
        + O(log(a) min(T,a/dist(a)))
        + O(min(log(T)/log(a), T log(T))),

onde dist é a distância à potência de primo mais próxima distinta de a. Sob RH, dividindo por sqrt(a) e tomando T~n, os dois primeiros erros combinados são O(n log n loglog n). O termo de distância é no máximo O(log n) nesta escala, e o termo final é menor. A cota fornecida não melhora sequer a ordem da estimativa trivial O(n log n) para o total de fases. Em particular, não demonstra o controle pontual de C(n) exigido pela Etapa 03. A estrutura multiplicativa de a zera o termo principal, mas não zera os erros. Isso não exclui uma versão futura mais fina da fórmula.

## 2. Proposição de energia discreta

Escreva u_n=log(n(n+1)), L_n=log(1+1/n) e sinc(t)=sin(t)/t, sinc(0)=1. Seja

    Z_n = sum_{gamma>0} sinc²(gamma L_n/2) exp(i gamma u_n),
    C(n) = Re Z_n.

Para n>=2 a soma converge absolutamente por N(T)=O(T log(T+2)) e o decaimento quadrático. Afirmamos que, para todo inteiro N>=2,

    sum_{N<=n<2N} |Z_n|² << N² log²(2N),

com constante absoluta. Não supomos simplicidade dos zeros. Esta estimativa não requer RH para as ordenadas; RH entra na identidade aritmética da Etapa 03. É uma adaptação elementar da técnica de médias quadráticas do tipo Selberg, não uma alegação de resultado inédito.

### Lema A: média quadrática em intervalo de comprimento limitado

Se H(t)=sum_{gamma<=2T} b_gamma exp(i gamma t) é uma soma finita sobre ordenadas positivas (repetições contadas), T>=2, então em qualquer intervalo J de comprimento <=4,

    integral_J |H(t)|² dt << log(2T) sum |b_gamma|².

Prova: a fórmula de Riemann–von Mangoldt dá N(t+1)-N(t)=O(log(t+2)), uniformemente, usando diferenças de sua estimativa com erro O(log(t+2)). Para incluir extremos basta alargar em uma unidade. Escolha um majorante suave não negativo phi, de suporte compacto, >=1 em [-2,2], e translade-o ao centro de J. Expandindo a integral ponderada obtemos uma forma quadrática em b com núcleo de módulo <= C (1+|gamma-gamma'|)^(-2), por duas integrações por partes. A soma de cada linha do núcleo é O(log(2T)): agrupe gamma' por faixas unitárias de distância e use a série convergente de inversos quadrados. Por 2|b_gamma b_gamma'|<=|b_gamma|²+|b_gamma'|², a forma é majorada pelo máximo da soma de uma linha vezes sum |b_gamma|². Constantes independem da translação.

### Lema B: amostragem de frequências até 2T

Se t_j estão em um intervalo de comprimento <=2, separados por pelo menos 1/(2N), e T>=N>=2, então

    sum_j |H(t_j)|²
      << T integral_J |H(t)|² dt + T^(-1) integral_J |H'(t)|² dt
      << T log(2T) sum |b_gamma|²,

em J um intervalo comum de comprimento <=4 que inclui as vizinhanças dos t_j.

Prova: tome intervalos centrados nos t_j de comprimento ell=1/(4T), portanto disjuntos. Pelo teorema fundamental do cálculo, Cauchy–Schwarz e média em cada intervalo I_j,

    |H(t_j)|² <= (2/ell) integral_{I_j}|H|²
                           + 2 ell integral_{I_j}|H'|².

Some e aplique o Lema A a H e H', cujos coeficientes são i gamma b_gamma. Como gamma<=2T, resulta a desigualdade.

### Frequências baixas: gamma<=N

Defina P_N(t)=sum_{0<gamma<=N} exp(i gamma t). A transformada da tenda fornece

    Z_n^low = (1/L_n) integral_{u_n-L_n}^{u_n+L_n}
                          (1-|t-u_n|/L_n) P_N(t) dt.

O peso normalizado tem integral 1. Por Cauchy–Schwarz,

    |Z_n^low|² <= (1/L_n) integral_{2log n}^{2log(n+1)} |P_N(t)|² dt.

Os intervalos são adjacentes e têm interiores disjuntos. Para N<=n<2N, 1/L_n<=n+1<=2N. A união tem comprimento 2log 2. Aplicando Lema A com b_gamma=1 e N(N)=O(N log N),

    sum_n |Z_n^low|² << N * N log²(2N).

Esta etapa explora exatamente a geometria dos quadrados consecutivos.

### Frequências altas: blocos T<gamma<=2T, T=2^j N

Defina H_T(t)=sum_{T<gamma<=2T} gamma^(-2) exp(i gamma t). A identidade sinc²(z)=2(1-cos(2z))/(2z)² resulta diretamente em

    Z_n^T = [2H_T(u_n)-H_T(2log n)-H_T(2log(n+1))]/L_n².

Equivalentemente, sinc²(gamma L/2)=2(1-cos(gamma L))/(gamma² L²).

Cada uma das três sequências de pontos tem separação >=1/(2N) e está no intervalo [2log N,2log(2N)]. De fato u_{n+1}-u_n=log(1+2/n), e as diferenças nos extremos são 2log(1+1/n) ou 2log(1+1/(n+1)). Usando Lema B com b_gamma=gamma^(-2),

    sum_n |H_T(t_n)|² << T log(2T) * T^(-4) * T log(2T)
                        = T^(-2) log²(2T).

Como L_n^(-2)<=4N², cada bloco tem norma l² em n de ordem <= N² log(2T)/T. Pela desigualdade triangular em l² e a soma geométrica dos blocos,

    ||Z^high||_2 << N² sum_{j>=0} log(2^(j+1)N)/(2^j N)
                  << N log(2N).

A passagem para infinitos blocos é justificada pela convergência absoluta para cada n e pela soma convergente das normas. Combinando com a parte baixa, ||Z||_2<<N log(2N), o que prova a proposição. Segue também a cota para C(n)=Re Z_n.

Nota de notação: a identidade usada na prova é precisamente sinc²(gamma L/2)=2(1-cos(gamma L))/(gamma² L²); não confundir com sinc normalizada por pi, usada na implementação NumPy.

## 3. Consequência sob RH: poucas janelas excepcionais

Etapa 03: S_n=M_n-2n L_n C(n)-V_n; M_n~n, V_n=O(n^-5). Sem primo em (n²,(n+1)²), S_n<=B_n=O(log n log log n), pelo limite das potências próprias de primos. Assim, para n suficientemente grande,

    C(n)>=(M_n-V_n-B_n)/(2nL_n)>=n/3.

Para os n desse tipo em [N,2N), cada C(n)²>=N²/9. Pela proposição,

    # {n in [N,2N): sem primo} << log²(2N).

Mais geralmente, para qualquer eta>0 fixa, # {n in [N,2N): |C(n)|>=eta n} << eta^(-2) log²(2N). Portanto a densidade ponderada esperada vale para quase todas as janelas, com limiar relativo fixo. A afirmação de que não existe exceção ainda não foi estabelecida. A constante implícita não é numérica; o resultado não gera uma lista de candidatos, nem limita o total de exceções por uma constante.

Acumulando blocos diádicos, obtemos O(log³ X) possíveis janelas vazias até a base n=X. Não se conclui que haja apenas finitas exceções. Esta é uma consequência condicional das estimativas clássicas. Bazzanella, Primes between consecutive squares, Archiv der Mathematik 75 (2000), 29–34, DOI https://doi.org/10.1007/s000130050469, já investiga conjuntos excepcionais e usa resultados do tipo Selberg. Versão de autor: https://iris.polito.it/handle/11583/1397858 . A redução espectral aqui é uma derivação própria no âmbito do projeto, não prova de prioridade ou de uma melhora dos melhores resultados da literatura.

## 4. Um novo alvo suficiente, não demonstrado

Uma cota de quarto momento

    sum_{N<=n<2N} |C(n)|^4 << N^(3) log^A(2N)

para alguma constante fixa A (ou, mais geralmente, o(N^4)) seria suficiente para excluir todas as exceções para N grande: cada eventual falha contribui pelo menos N^4/81. Ainda seria preciso obter limiar efetivo ou fechar independentemente a faixa finita. Não confundimos essa condição com uma consequência conhecida de RH. A cota quadrática atual combinada com a cota pontual trivial O(n log n) só dá O(N^4 log^4 N) para o quarto momento, insuficiente.

A expansão do quarto momento em blocos envolve combinações gamma1+gamma2-gamma3-gamma4, com fases e pesos. A contagem unitária de zeros não garante cancelamento dessas combinações; tampouco a correlação de pares, sem estimativa adequada e uniforme, basta automaticamente. Investigar literatura de momentos de Selberg, grandes desvios e correlações de ordem superior antes de propor novo teorema. Uma estimativa só em média contínua deve justificar a passagem aos centros discretos, como fizemos para o segundo momento.

## 5. Diagnóstico numérico, executado localmente

    python research/esmeralda/phase_energy_test.py --test
    python research/esmeralda/phase_energy_test.py

Dependências: Python, NumPy, SciPy. 4/4 testes passaram. Verificadas as duas identidades de frequências em somas finitas, inclusive com repetição de ordenadas, a geometria das janelas e um exemplo artificial sem massa no intervalo. As frequências usadas nesses testes são amostras fixas, algumas artificiais; não certificam zeros.

O relatório computa a fórmula aritmética ponderada diretamente por crivo e soma de von Mangoldt para n=16..1023, 1008 janelas consecutivas. C é inferido da fórmula explícita sob RH; NÃO obtido por uma soma independente de zeros. O limiar n/3 é usado como referência numérica, não como garantia efetiva para valores pequenos.

| N | número de n | soma C(n)^2 | máximo C(n)/n | C>=n/3 | janelas sem primo |
|---:|---:|---:|---:|---:|---:|
|16|16|48.11212794|0.12736154|0|0|
|32|32|366.19669228|0.15956517|0|0|
|64|64|2574.90883510|0.13218780|0|0|
|128|128|11420.81025580|0.13206664|0|0|
|256|256|70250.35072609|0.11769879|0|0|
|512|512|328468.51358964|0.11097739|0|0|

A aritmética de ponto flutuante não certifica as aproximações. Nenhum teste estabelece a cota assintótica. A demonstração dos lemas é em texto; não houve Lean, execução de CI upstream ou gastos. A main deve permanecer intacta.

## 6. Referência para contagem de zeros

Riemann–von Mangoldt, N(T)=(T/(2pi)) log(T/(2pi e))+O(log(T+2)).
Exposição: https://mathworld.wolfram.com/Riemann-vonMangoldtFormula.html (usar a fórmula de contagem, não uma afirmação assintótica pontual para a diferença de contagens em uma unidade: a cota O(log T) é suficiente).
