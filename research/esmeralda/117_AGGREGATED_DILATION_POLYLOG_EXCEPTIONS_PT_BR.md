# Etapa 117 — Agregação espectral de dilatações: exceções semiprimas polilogarítmicas sob RH

13/12/2026. HEAD inicial 9e8dd28d7fddf4eb800bccbc32ccc5aed0647488 (116), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 110,112,116,108. Decisão: retirar a desigualdade triangular aplicada a cada primo na etapa 116 e somar as dilatações ANTES do segundo momento. Resultado condicional a RH; não é cota pontual de E_Q inteiro nem prova de Legendre. A cota de fronteira 110 e as equivalências 112 são entradas internas, não reprovadas integralmente nesta rodada. Não usamos os lemas assinados 105–108.

## 1. Enunciados

Mantenha H=2n+1, X=n², W_n(t)=30v²(1-v)², v=(t-X)/H no suporte, zero fora. U(n)=sum_{X<pq<(n+1)²,p<q}2log p W_n(pq), p,q primos. Escreva L=log N. Sob RH existem constantes absolutas C,C' tais que

    sum_{N<=n<2N} (|U(n)/H-2log2|-C/L)_+² <= C' L³.             (1)

Em particular, para qualquer tolerância fixa η>0, o número de bases com |U(n)/H-2log2|>η é O_η(log³ N). Mais geralmente, para η>=2C/L a cota é O(η^-2 L³). Isso melhora a frequência bilateral da 114 e a economia de potência N^.995 da 116 para o limiar 2. Pela aproximação pontual da 112, o mesmo número O_D,η(log³ N) vale para F_{Q_*}/H e min_{Q<=n^D} F_Q/H fora de qualquer tolerância fixa de 2log2, D fixo. Não se afirma a mesma precisão C/L para F_Q*, porque a perda de semiprimos pela coprimalidade é O(loglog n/log n).

Para o primorial Q_*(n) da etapa 116, 0<δ<=10^-4 fixo, S(n)=C_{Q_*}-1, e 1/loglog N<=η<=1, obtemos também

    #{N<=n<2N: |R_{Q_*}/(H S(n))-1|>η}
           <<_δ η^-2 (log N)^3 (loglog N)^2.                  (2)

A cota (2) é somente para o primorial, não para o mínimo adaptativo. A cota comum do mínimo da 116 continua válida; não retiramos os módulos da soma de desvios absolutos no cap de sua seção 4.

## 2. Lema de agregação (RH)

Para coeficientes complexos fixados no bloco, c_d suportados em 1<=d<=D<=N, ponha

    B_d(n)=sum_m Λ(m) W_n(dm),
    A=sum_{d<=D}|c_d|²/d,
    P(t)=sum_{d<=D} c_d d^(-1/2-it).

Provamos

    ||sum_d c_d (B_d/H-1/d)||_{l²(N<=n<2N)}
          << L sqrt(log(2D) A).                              (3)

Norma NÃO normalizada. Pela fórmula explícita suavizada da 116, eq.(3), o erro agregado, antes de dividir por H, é

    -sum_γ P(γ) integral g_n(v)e^(iγv)dv
    -sum_d c_d sum_{j>=1} d^(2j) tilde W_n(-2j),

onde g_n(v)=exp(v/2)W_n(exp(v)). A fórmula assume RH; os sinais, a regularidade C^1, a convergência absoluta e a cota de zeros triviais são como na 116. A soma finita em d pode ser trocada com a série absolutamente convergente. Para os triviais, |sum_j ...|<<d²/N^5; a norma após dividir por H é <<sqrt(N)/N^6 sum |c_d| d² <= sqrt(A) N^(-5/2), por Cauchy e sum_{d<=N}d^5<<N^6.

### 2.1. Amostragem do polinômio nos zeros

Se V>=N, as frequências log d têm espaçamento mínimo >=1/D para D>=2 (log((d+1)/d)>=1/(d+1)). O corolário 2 eq.(1.8) de Montgomery–Vaughan, Hilbert's inequality (1974), p.74, dá para qualquer intervalo J de comprimento O(V)

    integral_J |P(t)|² dt << V A,
    integral_J |P'(t)|² dt << V log²(2D) A.

A translação muda apenas as fases dos coeficientes; D=1 é imediato. Para cada intervalo unitário I, por integrar a derivada de |P|² a partir de um ponto onde seu valor não supera a média,

    sup_I |P|² <= integral_I |P|² + 2 integral_I |P P'|.

O número de zeros, incluindo multiplicidades, em cada I contido em [-2V-1,2V+1] é O(log(2V)) pela fórmula de Riemann–von Mangoldt. Some os supremos dos intervalos inteiros que cobrem [-2V,2V] e use Cauchy UMA vez nas integrais. Segue

    sum_{|γ|<=2V}|P(γ)|² << V log(2V) log(2D) A.              (4)

Nenhuma conjectura de espaçamento ou correlação de pares; também não precisamos da fórmula de Landau–Gonek. O fator log(2D) de amostragem não foi omitido.

### 2.2. Transferência para as janelas

Como na 116, a desigualdade de linhas para qualquer intervalo fixo de comprimento limitado J0 contendo os suportes,

    integral_J0 |sum_{|γ|<=2V} b_γ e^(iγv)|² dv
        << log(2V) sum |b_γ|²,

segue de um majorante suave com transformada O((1+|u|)^-2), contagem de zeros por intervalo unitário e 2|b b'|<=|b|²+|b'|². Não se depende da translação de J0. Para |γ|<=N, Cauchy em cada suporte, integral |g_n|²<<N, e disjunção de interiores dão energia antes da divisão por H

    << N * log(2N) * sum_{|γ|<=N}|P(γ)|²
    << N² L² log(2D) A.

Para V<|γ|<=2V, V=2^j N, j>=0, integre duas vezes por partes, usando g_n e g_n' nulos nas fronteiras e integral |g_n''|²<<N^5. A energia fica

    << N^5 log(2V) V^-4 sum_{|γ|<=2V}|P(γ)|²
    << N^5 V^-3 log²(2V) log(2D) A.

Somar as NORMAS das bandas, não as energias sem justificar ortogonalidade, e dividir por H>=2N dá (3), pois sum_j 2^(-3j/2)(L+j)<<L. As duas perdas logarítmicas de contagem de zeros vêm de lugares distintos. A inovação nesta etapa do projeto é preservar P(γ) em (4), não uma nova desigualdade clássica de grandes crivos.

## 3. Setor semiprimo integral

Congele o menor primo p<=N. Para n>=N e X<pq<(n+1)² temos q>p para esse corte. Defina

    c_p(n)=2log p/(2log n-log p)
          =2 sum_{k>=1}(L/log n)^k (log p/(2L))^k.

O coeficiente é positivo e <=2. Para cada k congele c_{p,k}=(log p/(2L))^k. Como log p/(2L)<=1/2 e sum_{p<=N}log²p/p<<L² (Mertens e soma parcial),

    A_k=sum_{p<=N} c_{p,k}²/p << 4^(-k).

Aplique (3) a cada k, com D=N, multiplique pela função 2(L/log n)^k de supremo <=2, e some as normas. A série geométrica converge, de modo que

    ||sum_{p<=N} c_p(n)(B_p/H-1/p)||_2 << L^(3/2).             (5)

Note que a dependência em n NÃO foi ignorada na aplicação de (3). A soma determinística sum_{p<=N}c_p(n)/p=2log2+O(1/L) uniformemente no bloco, por Mertens e soma parcial (como 114), pois log n=L+O(1).

### 3.1. Erro de potência própria e fronteira, ambos pontuais

Na parte prima de B_p, log q=2log n-log p+O(1/N), com diferença não negativa. Portanto sum c_p B_p difere de U_{<=N} por dois termos não negativos: substituição de log q, O(1) no total (cada par contribui O(1/N) e há O(H) inteiros com fatoração semiprima única), e potências próprias q^e, e>=2. Para estas, p<=N e m=q^e>=X/N>=N; para cada m o intervalo de p tem comprimento H/m<=5, logo O(1) possibilidades inteiras.

Para e>=3, q<=(4N²)^(1/3) e e=O(log N), portanto O(N^(2/3)L) representações. Para e=2 com q<=N^(2/3), O(N^(2/3)) representações pela mesma contagem. Para e=2 com q>N^(2/3), p<4N^(2/3); fixado p, o intervalo (n/sqrt p,(n+1)/sqrt p) tem comprimento <=1, logo no máximo uma base q. Assim O(N^(2/3)) representações nesse último setor. Cada peso c_p Λ(q^e) W_n(pq^e) é O(L). O erro total dividido por H é O(N^-1/3 L²), uniformemente. Esta contagem evita a perda P L/sqrt N da etapa 116; não depende de RH. Ela NÃO estima todos os quadrados próprios de R_Q, somente os que contaminam esta convolução p Λ.

Para a fronteira p>N, aplique (1) da etapa 110, Q=1, a=1, eta=1-log N/log n<=log2/log n, sigma fixo 1/60. Então 0<=U-U_{<=N}<<H/L, inclusive n=N. Se eta=0 a contribuição é vazia. A estimativa da fronteira é uma entrada interna demonstrada em texto com o crivo de Selberg e a discrepância de Granville–Ramaré; não é consequência da contagem de potências. Assim, com C absoluto grande,

    |U/H-2log2| <= |sum_{p<=N} c_p(n)(B_p/H-1/p)| + C/L.

Eleve a parte positiva ao quadrado e aplique (5), obtendo (1). Pela etapa 112, a diferença pontual entre U/H, F_{Q_*}/H e min F_Q/H é o_D(1). Para tolerância fixa isso pode ser absorvido em η/2 para N suficientemente grande. Não se conclui uma cota pontual para todo E_Q.

## 4. Aplicação ao orçamento quadrático do primorial

Use δ,Q_*,z,S0,A_cut da etapa 116, seção 4: z é o maior primo de Q_*(N), S0=S(N)~1/(z log z), z~δ L; A_cut=floor(B z), B=K/η, K fixo grande. 1/loglog N<=η<=1, A_cut<z², A_cut²<=N eventualmente. O log do orçamento δ log n varia em no máximo δ log2 no bloco, enquanto os saltos consecutivos entre logs de primoriais nesta faixa são >=log z. Logo Q_*(n) assume no máximo DOIS valores (mesmo que o ponto inicial esteja imediatamente abaixo do salto seguinte). Para cada valor possível Q_j, o corte a<=A_cut, a>=2, (a,Q_j)=1 consiste apenas de primos a>z_j. Para cada máscara fixa, aplique (3) com d=a², c_d=1 nesses a, zero nos demais, D=A_cut². A energia dos coeficientes A=sum_{z_j<a<=A_cut, a primo}1/a²<=S0. Conclui-se

    ||sum_{z_j<a<=A_cut,a primo}(B_{a²}/H-a^-2)||_2²
        << L² log(2A_cut²) S0 <<_δ L² log z S0.

A norma é sobre o bloco INTEIRO para cada máscara, não somente sobre as bases onde ela foi escolhida. No uso efetivo, o cofactor primo para a<=A_cut excede n^δ e é coprimo de Q_j; remover potências próprias custa O(A_cut L²/H) pontualmente, como na 116. A cauda real de R_{Q_*}/H, acima de A_cut, é O(S0/B+S0²+L^-3+N^-1/3 L+L^6/N) pela contagem pontual rederivada na seção 4 da 116. A cauda determinística C_Q-1 tem cota O(S0/B+S0²), por soma de recíprocos de primos e produto de Euler para os compostos rugosos. Logo as duas caudas e a remoção de potências são <=η S(n)/2, para K grande e N suficientemente grande em função de δ, uniformemente na faixa de η. A diferença entre S(n) e o principal truncado usa a máscara efetiva, não S0 como centro. Por Chebyshev e união sobre no máximo duas máscaras,

    # exceções << η^-2 L² log z / S0
                 <<_δ η^-2 L³ (loglog N)^2.

Isto prova (2). Não se reivindica melhora pontual da cauda. O ganho é uma economia de quase um log N sobre a cota polilogarítmica anterior para a massa do primorial específico; o piso simultâneo para Q arbitrário da 116 não é atingido por este argumento.

## 5. Testes e fontes

Código aggregated_dilation_test.js, corpo run executado em V8 antes de publicar o mesmo texto. Teste físico das janelas, crivo de menor fator, identificação independente de semiprimos livres de quadrados, separação de potências próprias, expansão geométrica e fatoração de fases em ordenadas ARTIFICIAIS. Verifica também a contagem de máscaras em orçamento finito n² e a identidade de dobra a²p para corte pequeno. Todas as comparações de pesos logarítmicos são de ponto flutuante com tolerâncias explícitas, não aritmética exata. A verificação das máscaras não simula δ assintótico; não se testou a desigualdade espectral infinita, zeros reais, RH, nem Lean. A primeira versão sem máscaras também foi executada; a saída da versão publicada é:

{
  "windows": 1008,
  "physicalPairs": 209583,
  "powerPairs": 3225,
  "foldChecks": 69056,
  "seriesChecks": 69056,
  "identityChecks": 3024,
  "spectralChecks": 252,
  "maskChecks": 1008,
  "squareChecks": 411,
  "maxIdentityError": 3.183231456205249e-12,
  "maxSpectralError": 1.4295509220829672e-13,
  "rows": [
    {
      "N": 16,
      "rmsAggregatedError": 0.15939366297790064,
      "rmsFullU": 0.6051917691571286,
      "maxPowerNormalized": 0.21498873948520106,
      "maxFrontierNormalized": 0.5494095030349092,
      "primorialMasks": 1
    },
    {
      "N": 32,
      "rmsAggregatedError": 0.14702555230310727,
      "rmsFullU": 0.4448604202947144,
      "maxPowerNormalized": 0.09369168828896245,
      "maxFrontierNormalized": 0.2913833324353099,
      "primorialMasks": 2
    },
    {
      "N": 64,
      "rmsAggregatedError": 0.13298408829129404,
      "rmsFullU": 0.3852846536593435,
      "maxPowerNormalized": 0.09649551945569208,
      "maxFrontierNormalized": 0.32896363322312866,
      "primorialMasks": 1
    },
    {
      "N": 128,
      "rmsAggregatedError": 0.10481476706216572,
      "rmsFullU": 0.3251680505531551,
      "maxPowerNormalized": 0.07847094701190897,
      "maxFrontierNormalized": 0.31466745461590917,
      "primorialMasks": 2
    },
    {
      "N": 256,
      "rmsAggregatedError": 0.08448684523283809,
      "rmsFullU": 0.28911358669287207,
      "maxPowerNormalized": 0.041799921453252335,
      "maxFrontierNormalized": 0.26217313193364616,
      "primorialMasks": 1
    },
    {
      "N": 512,
      "rmsAggregatedError": 0.0657500015784215,
      "rmsFullU": 0.24844258779333114,
      "maxPowerNormalized": 0.036245271712844314,
      "maxFrontierNormalized": 0.2398504310735607,
      "primorialMasks": 2
    }
  ]
}

Fontes efetivamente consultadas nesta rodada:
- Montgomery e Vaughan, Hilbert's inequality, J. London Math. Soc. 8 (1974), 73–82, Cor.2, eq.(1.8), p.74, visualmente conferida: https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf .
- Conrey, Ghosh e Gonek, Simple zeros of the Riemann zeta-function, PLMS 76 (1998), p.497, fórmula de contagem com multiplicidade e S(T)<<log T visualmente conferida: https://sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/simplezeros.pdf . Não usamos o teorema de simplicidade.
- Tao, 254A Supplement 3, 15/12/2014, exercício 47, fórmula explícita suavizada, https://terrytao.wordpress.com/2014/12/15/254a-supplement-3-the-gamma-function-and-the-functional-equation-optional/ . Entradas 110,112,116 explicitadas nas deduções.

Saldo: redução de N^.995 para O(log³ N) na exceção semiprima sob RH, agora bilateral e com tolerância variável; melhora da frequência do orçamento quadrático do primorial, não do mínimo adaptativo. Nenhuma cota elimina a última exceção, nem fecha E_Q incluindo quatro ou mais fatores de expoente ímpar. Próxima prioridade: usar a mesma agregação em convoluções com mais fatores, preservando o sinal, ou obter informação pontual nas janelas excepcionais. Não transferimos theta lifts. A dependência RH é lógica; nenhuma nova auditoria da prova externa de RH. Revisão independente e originalidade científica pendentes. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
