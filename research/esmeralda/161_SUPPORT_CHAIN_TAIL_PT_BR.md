# Etapa 161 — Transporte por cadeias finitas: 16 novas cotas sem enumerar trajetórias

15/12/2026. HEAD inicial 935ec8877ccea5c1887dacd217c5a2ceb3d20911 (160), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35 (cab7e815b196141927deb0db14c96c5bd9d8a7af) e 158–160. Resultado no modelo contínuo auxiliar, não sobre divisores reais. Sem reivindicação de novidade, revisão independente ou formalização Lean.

## 1. Resultado

    sum_{k=5}^{21} m_k >= 1227265447763366723/2^60 > 1.0644,
    sum_{k=0}^{21} m_k >= 6436527138830040170/2^60 > 5.5827.

A cota disponível na 160 era >5.0534. O ganho nesta cota certificada é superior a 0.52. A parcial ainda não ultrapassa 2 exp(2 gamma) (~6.344); não se demonstrou que o principal profundo excede 2. Tampouco uma cota inferior do principal é cota inferior de E_Q.

| k | numerador inferior sobre 2^60 | decimal indicativo |
|---:|---:|---:|
| 6 | 276952238021040926 | 0.240217774510 |
| 7 | 143600574276723050 | 0.124553643681 |
| 8 | 79998034769444018 | 0.069387234473 |
| 9 | 45903391742071167 | 0.039814845641 |
| 10 | 26636224878790328 | 0.023103242304 |
| 11 | 15519582159384499 | 0.013461091755 |
| 12 | 9055864767770711 | 0.007854710604 |
| 13 | 5287016181258607 | 0.004585755544 |
| 14 | 3087266239209058 | 0.002677776611 |
| 15 | 1802881400121621 | 0.001563750345 |
| 16 | 1052860520066205 | 0.000913210931 |
| 17 | 614862944990927 | 0.000533308593 |
| 18 | 359076646048164 | 0.000311449344 |
| 19 | 209699060933288 | 0.000181884942 |
| 20 | 122463307682501 | 0.000106219987 |
| 21 | 71518030714461 | 0.000062032003 |

A cota conjunta usa uma distribuição de massa única, evitando otimizar cada termo separadamente.

## 2. Lema de cadeias finitas

Se f em L1(R) tem suporte em [-A,A], A>0, c>0, então

    ||D_c f||_1 >= ||f||_1 / ceil(A/c),
    D_c f(x)=(f(x-c)-f(x+c))/2.

Decomponha a reta em classes módulo 2c e integre x na faixa [0,2c). Para quase todo x há no máximo N=ceil(A/c) pontos da cadeia no suporte (se A/c é inteiro, os empates de extremos formam conjunto nulo). Escreva v_i=f(x+2ci), prolongado por zeros. A variação discreta sum |v_i-v_(i-1)| é >=2 max |v_i|, pois a cadeia parte e termina em zero; max |v_i|>=sum |v_i|/N. Integre e divida por 2. Tonelli aplica-se aos módulos. Válido para f assinado ou complexo. Se c>=A, N=1 e há disjunção a.e. A constante é ótima para funções arbitrárias: basta usar valores iguais ao longo das cadeias máximas, em uma faixa de classes de medida positiva. Não se reivindica otimalidade na família de diferenças de g_a.

## 3. Estado reduzido e transferência inferior

Na 158–160, f_0=g_a com a uniforme em (0,1), f_k=D_1 S_(r_k) f_(k-1), S_r f(x)=f(x/r)/r, razões r_k independentes de densidade 2r. Ponha rho_k=||f_k||_1, A_0=1+a, A_k=1+r_k A_(k-1). Então suporte em [-A_k,A_k], 0<=rho_k<=1, rho_(k+1)>=rho_k/ceil(r_(k+1) A_k).

Guarde índice superior J_0=ceil(M(1+a)), uniforme em M+1,...,2M; J_(k+1)=M+ceil(r_(k+1) J_k). Se J_k=j, l=ceil(rj), Pr(l)=(2l-1)/j², 1<=l<=j. Assim A_k<=J_k/M e rho_(k+1)>=rho_k/ceil(l/M). Arredondar o suporte para cima piora, não melhora, a cota inferior. A independência é do modelo contínuo apenas.

Defina p_k(j)=Pr(J_k=j), mu_k(j)=E[rho_k 1_{J_k=j}], 0<=mu<=p. A transferência inferior é

    mu_(k+1)(M+l) >= sum_{j>=l} mu_k(j) (2l-1)/(j² ceil(l/M)).

Inicialmente mu_0=p_0. Para os primeiros dois passos, as fórmulas da 155 e 159 dão rho_1>=3/4, rho_2>=2/3: h=(a+1-c)_+<=a e j'=(a+1+c-2e)_+<=a para e>=c>=1, e as perdas são h²/(4a), j'²/(12a). Reforçamos mu_lower tomando o máximo do transporte e p_lower vezes essas constantes.

## 4. Programação dinâmica e dual

Defina F_0(j)=1,

    F_(t+1)(j) = (1/j²) sum_{l=1}^j (2l-1) F_t(M+l)/ceil(l/M).

Por repetição do lema e independência das razões futuras, m_(5+t)>=sum_j mu_5(j)F_t(j). Substituindo F_t pela soma F_0+...+F_T obtém-se a cota conjunta. A soma numeradora é um prefixo: O(J) por nível, J<= (7+T)M, transporte inicial O(M²) para cinco passos fixos.

Para pesos inferiores w_j>=0 e lambda>=0, use a cota m5_lower=150632786332304/2^48 da 160:

    sum_j mu_5(j) w_j >= lambda*m5_lower
      + sum_{w_j>=lambda} mu_lower(j)(w_j-lambda)
      + sum_{w_j<lambda} p_upper(j)(w_j-lambda).

Os sinais são essenciais: usa-se a cota superior de p quando a diferença é negativa. Nenhuma independência entre rho_5 e J_5. Escolhe-se lambda ordenando pesos e preenchendo a massa residual nas menores ponderações; qualquer lambda não negativa é válida. A cota conjunta usa uma única aplicação do dual.

## 5. Certificação

support_chain_tail_161.js: BigInt, escala S=2^60. As probabilidades superiores são arredondadas para cima em cada parcela, inferiores e transportes de mu e F para baixo. Dual em unidades S² com divisão final para baixo, inclusive se negativo. Cotas de m_1,...,m_4 arredondadas para baixo, m_0=1. Dependência explícita dos resultados anteriores da 158–160; o código não reexecuta a certificação de m_5 da 160.

Executado em V8 repetidamente nas configurações (64,16) e (32,12), com numeradores coincidentes. M=64: 174560 transições, 14848 estados de cauda, limite 6436527138830040170/2^60. M=32: 43760 transições, 4800 estados, limite 6427861137189701291/2^60 até k=17. Em cada configuração: 1024 verificações exatas em funções de células inteiras e 1024 exemplos de igualdade, além de verificações das massas em cada nível. Os resultados decimais são ilustrativos.

Exploração anterior nesta rodada por sobreposições de pares (3.000 amostras em ponto flutuante, semente fixa 161) apresentou perda potencial excessiva: média de aproximadamente 0.773 no nono passo. Não utilizada como prova.

Fonte primária de contexto para a passagem de Mertens da 158: Rosser–Schoenfeld, Approximate formulas for some functions of prime numbers (1962), p.68, eqs. (2.30)–(2.32), https://doi.org/10.1215/ijm/1255631807 ; PDF https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf, página 68 conferida visualmente. O lema de cadeias e transporte são deduzidos aqui e não dependem de RH nem revalidam a passagem aritmética.

## 6. Decisão e limites

Ganho de 16 novas cotas positivas e >0.52 na soma disponível sem enumerar trajetórias. A redução a suporte descarta o perfil de sinais; m6_lower~0.240 e m7_lower~0.125 ilustram a perda, não são medições dos m_k reais. Ainda faltam cerca de 0.76 ao limiar. Aumentar apenas T apresenta rendimento decrescente. Priorizar retorno às restrições aritméticas de paridade acima de Y ou testemunha da norma com sinais. Sem nova cota pontual para E_Q ou R_Q, sem prova de Legendre ou RH. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
