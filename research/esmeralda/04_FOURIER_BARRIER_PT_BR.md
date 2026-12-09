# Etapa 04 — Otimização de Fourier e a barreira logarítmica

09/12/2026. Continuação da Etapa 03. Investigação independente sob RH; não demonstra Legendre, não invalida o preprint e não reivindica originalidade de resultados clássicos. Nenhuma modificação na prova upstream.

## 1. Referências e normalização comum

O'Neill, Kirkby, Astra e Fable, A prime between every two consecutive 11/5-th powers, 24/11/2026:
https://charlesponeill.com/maths-releases/legendre/legendre.pdf
Consultadas em particular a Definição 12, Lemas 13–16, Proposição 17 e Seção 4.2 (Lema 19, pp. 13–14). O preprint ainda não teve toda a computação finita reproduzida de forma independente.

Para um expoente alpha>=2, base n, escrevemos

    a = (n(n+1))^(alpha/2),
    D = (alpha/2) log(1+1/n),
    P = D sqrt(a).

Assim os extremos são a exp(-D), a exp(D), e P~(alpha/2)n^(alpha/2-1).
Se G é par, contínua, de suporte [-K,K], definimos F(y)=integral G(s) exp(2 pi i y s) ds.

Sob RH, a fórmula explícita ponderada é

    W = sum_m Lambda(m)/sqrt(m) G(log(m/a)/D)
      = M - Z - E0,
    M = P integral G(s) cosh(D s/2) ds,
    Z = D sum_gamma F(D gamma/(2 pi)) cos(gamma log a),
    E0 = D sum_{j>=1} a^(-2j-1/2) integral G(s) exp(-(2j+1/2)D s) ds.

A soma percorre os dois sinais das ordenadas, com multiplicidade. Assumimos a regularidade e convergência descritas na Etapa 03 e no artigo. Para Legendre, alpha=2; G triangular corresponde exatamente ao K_n da Etapa 03 dividido por n. O termo principal M=P F(0)+O_G(P D²).

## 2. O custo absoluto realmente diverge na escala de Legendre

Defina

    A(D) = D sum_gamma |F(D gamma/(2 pi))|,
    M_F = integral_R |F(y)| log|y| dy.

O Lema 16 do artigo estabelece uma cota superior com termo dominante ||F||_1 log(1/D). Para um kernel FIXO, podemos escrever também a assíntota bilateral:

    A(D) = ||F||_1 log(1/D) + M_F + O_F(D log(1/D)).

Hipóteses suficientes: F real, par, C^1, F=O((1+|y|)^-2), e integral_0^infty (1+log^+ y)|F'(y)| dy finita. Prova em texto: escreva N(t) = (t/2pi)log(t/2pi e)+O(log(t+2)) para a contagem das ordenadas positivas; aplique integração de Stieltjes a 2D integral_0^infty |F(Dt/2pi)| dN(t). A parte principal, por y=Dt/(2pi), é exatamente ||F||_1 log(1/D)+M_F. A integral do erro, após integração por partes, tem módulo <= O(D) integral_0^infty log(2+2pi y/D)|F'(y)|dy = O_F(D log(1/D)); o limite no infinito desaparece, e a função principal da contagem tende a 0 em t=0. |F| é absolutamente contínua em compactos. Esta é a mesma estimativa de contagem que subjaz ao Lema 16, não um teorema novo sobre zeros.

Para alpha=2, P->1, logo M->F(0), enquanto A(D) cresce como ||F||_1 log n. Para todo G fixo não nulo com F(0)>0, descartar as fases por |Z|<=A(D) não pode por si só produzir uma cota superior menor que o termo principal para todos os n grandes. Isso não diz que Z cresce como A; Z pode ser muito menor por cancelamento.

Para alpha>2, P cresce como uma potência positiva de n, dominando log n. Não se trata de um limite computacional nem de uma pequena diferença de constantes.

## 3. Comparação quantitativa do kernel triangular e dos doze cossenos

Esmeralda triangular: G(s)=(1-|s|)_+, F(y)=sinc(pi y)^2, com sinc(u)=sin(u)/u. F(0)=1 e ||F||_1=1 por inversão, pois F>=0 e G(0)=1. O momento logarítmico vale 1-gamma_E-log(2pi): para -1<r<1, integral_R F(y)|y|^r dy = (2pi)^(-r)/(Gamma(2-r)cos(pi r/2)). Diferenciar em r=0 (convergência dominada local em r) dá o valor. O momento integral usa o kernel fixo e não envolve zeros individuais.

G12 do artigo usa K=2 e 12 modos ímpares. Seus coeficientes estão atribuídos na implementação. A fórmula estável sem singularidades removíveis é

    F12(y)= K sum_j w_j [sinc_pi(2Ky+k_j/2)+sinc_pi(2Ky-k_j/2)],

com k_j=2j+1, sinc_pi(u)=sin(pi u)/(pi u). Deriva-se integrando os dois exponenciais de cada cosseno.

O artigo certifica F12(0)>1.00000063 e ||F12||_1<0.765870. Nosso cálculo independente de diagnóstico, NÃO certificado por arredondamento dirigido, obteve:
F12(0)=1.000000634064;
integral de |F12| em [-16,16]=0.765824813023;
limite analítico de cauda avaliado em ponto flutuante=3.98528858555e-06.
Assim a estimativa numérica do custo dominante J(G)=||F||_1/F(0) é aproximadamente 0.76583, em concordância com a cota publicada.

Importante: G12 não está confinado ao intervalo alvo [-1,1]; há contribuições das regiões 1<|s|<=2. O preprint controla essas contribuições por estimativas de crivo. Não estamos reproduzindo essa parte. O valor de J(G12) sozinho não compara a qualidade completa dos métodos.

Ao comprimir e normalizar o kernel para [-1,1], H(s)=2G12(2s), temos Hhat(y)=F12(y/2); portanto Hhat(0)=F12(0) e ||Hhat||_1=2||F12||_1. Seu J estimado passa a 1.53165, cerca de 53% acima do triangular. É a comparação desta compressão específica, não uma prova de que todo kernel com Fourier de sinal variável seja pior.

## 4. Optimalidade clássica do triangular na classe de Fourier não negativa

Proposição (caso clássico de Turán). Seja G contínua, real, par, suportada em [-1,1], F=Ghat>=0, F(0)>0, F em L^1 e F(y)=O((1+|y|)^-2). Então J(G)>=1.

Prova: periodize G com período 1; a série de Fourier tem coeficientes F(k), k inteiro, e converge absolutamente. No ponto zero, o valor da periodização é G(0), porque G(±1)=0. Assim G(0)=sum_{k inteiro} F(k)>=F(0). A inversão de Fourier dá ||F||_1=G(0), de onde J>=1. Para a tenda, F(k)=0 para inteiros não nulos, e a igualdade é atingida.

Referência histórica: Kolountzakis e Révész, Turán's Extremal Problem for Positive Definite Functions on Groups (2006), https://doi.org/10.1112/S0024610706023234 . O caso do intervalo é clássico, também associado a Boas e Kac. Não é resultado original do projeto.

### Barreira uniforme mesmo para kernels adaptativos não negativos

Se para cada D escolhermos G_D>=0, par, integrável, com suporte contido em [-K,K] para K fixo>0 e integral 1, então para |y|<=1/(6K) temos F_D(y)>=1/2, pois cos(2pi ys)>=1/2 no suporte. Portanto

    A_D >= D N(pi/(3KD))
        = (1/(6K)+o(1)) log(1/D).

A desigualdade continua verdadeira se a soma total divergir; para uso da fórmula explícita requeremos regularidade suficiente para convergência. O o(1) depende apenas da contagem de zeros e de K. Já o termo principal está entre P e P cosh(KD/2), mesmo para G_D variável. Assim trocar adaptativamente a forma de um kernel não negativo com largura normalizada limitada tampouco elimina a barreira de estimar os zeros em módulo. Não estendemos essa conclusão sem hipóteses a kernels de sinal variável, norma não controlada ou K crescente.

## 5. O objetivo correto: recuperar quantitativamente as fases

Defina o defeito espectral não negativo

    Q(D,a) = A(D)-Z
           = D sum_gamma (|F(D gamma/(2pi))|
                         -F(D gamma/(2pi))cos(gamma log a)) >= 0.

Para a tenda com suporte no intervalo dos quadrados, seja B_n o orçamento de potências próprias da Etapa 03. Na normalização desta etapa o limite dessas contribuições é B_n/n. Como W=M-A+Q-E0, basta demonstrar

    Q(D,a) > A(D)-M+E0+B_n/n.

O custo A cresce como log n, M tende a 1 e E0+B_n/n tende a 0. Precisamos recuperar a perda logarítmica inteira, salvo uma quantidade limitada. Isso equivale a uma cota unilateral não tautológica para Z; não decorre da não negatividade de W, nem foi provado aqui.

Para qualquer conjunto finito de ordenadas positivas até T, incluídos os conjugados, sua contribuição a Q é <=4D ||F||_infty N(T). Se T é fixo, ela tende a zero; se T=o(1/D), ela é o(log(1/D)) pela contagem de zeros. Em particular, para T=D^(-1)/(log(1/D))², o máximo é O(1/log(1/D)). O número de zeros explorados com seus sinais deve acompanhar a escala variável n, não apenas uma lista fixa, por maior que seja.

As Etapas 03 e 04 convergem para o mesmo gargalo: controle uniforme das fases na altura gamma~n (com margens logarítmicas), em a=n(n+1). Proposta de continuação: estudar os lemas de somas exponenciais de Landau/Gonek e de correlação de zeros, distinguindo rigorosamente limites médios e pontuais. Usar a geometria discreta de log(n(n+1)) sem assumir independência aleatória ou confundir ausência de contraexemplos finitos com prova. A contribuição assinada de zeros baixos já é usada no apêndice do preprint, para uma faixa finita; nossa próxima tarefa é avaliar a possibilidade de uniformidade.

## 6. Experimento reproduzível

Dependências: Python, NumPy 2.3.5, SciPy 1.17.0.

    python research/esmeralda/kernel_cost_test.py --test
    python research/esmeralda/kernel_cost_test.py --report

Execução local: 4 testes passaram em 0.112 s; quadratura direta das transformadas, singularidades removíveis, identidade de reescala/custos e escalas assintóticas. Valores do relatório:

| n | P (alpha=2) | P (alpha=2.2) | log(1/D) (alpha=2) |
|---:|---:|---:|---:|
| 10^3 | 0.999999958 | 2.194898142 | 6.908255071 |
| 10^6 | 1.000000000 | 4.379179095 | 13.815511058 |
| 10^10 | 1.000000000 | 11.000000000 | 23.025850930 |
| 10^14 | 1.000000000 | 27.630750747 | 32.236191302 |
| 10^20 | 1.000000000 | 110.000000000 | 46.051701860 |

Não comparamos todos os erros de crivo nem reexecutamos os certificados do artigo. Testes são numéricos, não uma verificação formal. Lean/Lake não estão instalados no ambiente local. Não houve PR upstream, merge, gastos ou alteração na main. A originalidade de aplicações específicas do programa Esmeralda continua em aberto.
