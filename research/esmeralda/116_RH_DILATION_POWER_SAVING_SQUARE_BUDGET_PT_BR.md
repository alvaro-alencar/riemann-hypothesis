# Etapa 116 — Dilatação espectral sob RH: economia de potência semiprima e exceção polilogarítmica do orçamento quadrático

13/12/2026. HEAD inicial confirmado 611164b8fd78124354eefe927defbf23e551779e (115), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 115, 82–84, 65, 110, 112 e, no contexto da pesquisa precedente, 54 e 114. Decisão: antes de procurar uma versão localizada de theta lifts, extrair a consequência quantitativa da fórmula explícita já usada na 54 diretamente para dilatações inteiras, e combinar uma tolerância fixa com a cota PONTUAL de fronteira 110. Isso remove a perda de suavização da 114. Adicionalmente, combinar o cap adaptativo da 83 com cauda pontual rugosa da 82 e a norma espectral, preservando a pequena escala relativa de R_Q. Ambos os novos resultados usam RH no sentido lógico. Não há demonstração nova de RH nem Legendre. Não pressupomos os lemas assinados 105–108.

## 1. Resultados

X=n², H=2n+1, Y=(n+1)², W_n(t)=30v²(1-v)², v=(t-X)/H no suporte [X,Y], zero fora. Notação de U, F_Q das etapas 112–114. Para N<=n<2N, sob RH:

    #{n: U(n)/H >= 2} << N^(199/200).                         (1)

O mesmo para F_{Q_*}/H e min_{Q<=n^D} F_Q/H, D>0 fixo, pela 112. Trata-se de economia de potência assintótica, contra a cota O(N(loglog N/log N)^2) da etapa 114 para este limiar fixo. Não afirmamos a mesma taxa de concentração para o desvio integralmente bilateral de U, nem uma cota para E_Q completo.

Para 0<δ<=10^-4 fixo, Q_*(n)=maior primorial <=n^δ, S(n)=C_{Q_*}-1, C_Q=sum_{(a,Q)=1} a^-2, M(n)=min_{Q<=n^δ} R_Q(n)/H, R_Q=sum_{a>=2,(a,Q)=1} sum_{(m,Q)=1} Λ(m) W_n(a²m), escreva L=log log N, T=log N. Para 1/L<=η<=1 (N grande em função de δ),

    #{n: max(|M(n)/S(n)-1|, |R_{Q_*}(n)/(H S(n))-1|)>η}
       <<_δ η^-2 T^4 (1+log(1/η))².                          (2)

Em particular, tolerância fixa: O_δ,η(log^4 N); tolerância 1/L: O_δ(T^4 L² (1+log L)²). A etapa 83 tinha cota INCONDICIONAL O_δ(N L^4/T²) para tolerância 1/L. (2) não a substitui como resultado incondicional. A mesma exceção controla simultaneamente o piso inferior relativo de TODOS os Q admissíveis, inclusive escolha adaptativa. Não se afirma que o primorial minimize exatamente a massa observada. A cota pontual da 82 não é melhorada aqui.

## 2. Lema espectral de dilatação (sob RH)

Defina B_d(n)=sum_m Λ(m) W_n(dm), para todo inteiro 1<=d<=N. Seja tilde W(s)=integral W_n(t)t^(s-1)dt. A fórmula explícita suavizada (etapa 54, agora com d em vez de a²) dá

    B_d(n)-H/d = -d^(-1/2) sum_γ d^(-iγ) integral g_n(v)e^(iγv)dv
                 -sum_{j>=1} d^(2j) tilde W(-2j),
    g_n(v)=e^(v/2) W_n(e^v).                                  (3)

O fator d^(-1/2) vem de Mellin, não d^-1. Incluem-se ambos os sinais de γ e multiplicidades. A fórmula suave é obtida da fórmula de von Mangoldt por integração por partes, ou por Mellin e resíduos de -ζ'/ζ. Para o kernel C^1 com segunda derivada limitada por partes, vale por aproximação suave em v: convolução com molificador preserva uma cota de norma L1 de segunda derivada, logo dominamos os termos espectrais por O_n,d((1+|γ|)^-2), absolutamente somáveis pela contagem de zeros. A soma sobre m é finita em suporte compacto afastado de 1, e a soma de zeros triviais é dominada geometricamente. A expressão (3) já usa RH. Os zeros triviais custam O(d²/N^5) uniformemente por tilde W(-2j)<=H N^(-4j-2).

Recorde a desigualdade elementar da 54 para qualquer intervalo I de comprimento limitado,

    integral_I |sum_{|γ|<=2V} b_γ e^(iγv)|² dv
        << log(2V) sum |b_γ|², V>=2.

Demonstração: majorar 1_I por translação de uma função suave fixa não negativa, cuja transformada decai como (1+|u|)^-2; expandir o quadrado, usar 2|b b'|<=|b|²+|b'|² e a contagem N(t+1)-N(t)=O(log(2+|t|)), derivada da fórmula de Riemann–von Mangoldt. A soma de cada linha do núcleo é O(log(2V)). Não se supõe espaçamento mínimo dos zeros. Para n=N,...,2N-1, os interiores dos suportes de g_n em v são disjuntos em [2log N,2log(2N)]. Temos integral |g_n|²<<N e integral |g_n''|²<<N^5, pois amplitude O(N), suporte O(1/N), derivadas de ordem j<=2 de amplitude O(N^(j+1)). A derivada primeira é contínua nos extremos, de modo que duas integrações por partes não geram termos de fronteira.

Para |γ|<=N, Cauchy em cada suporte e soma dão norma l² do conjunto de integrais em (3) <=C N log N, já que o número de zeros é O(N log N). Para V<|γ|<=2V, V=2^j N, integre duas vezes por partes e aplique a desigualdade com b_γ=d^(-iγ)/(iγ)^2. A energia l² é <<N^5 V^-3 log²(2V). A soma das normas das bandas é O(N log N), incluindo o fator d^(-1/2) somente ao final. Após dividir por H e absorver os zeros triviais:

    || B_d(n)/H-1/d ||_{l²(N<=n<2N)} << log N / sqrt(d)       (4)

uniformemente em d<=N. Esta é norma NÃO normalizada em n. A contagem de potências próprias m=b^e no suporte de W(dm), para cada e>=2, tem no máximo uma base: o comprimento ((n+1)²/d)^(1/e)-(n²/d)^(1/e) <=1 pela concavidade de t^(2/e), d>=1. Assim retirar todas as potências próprias custa O(log² N) antes de normalizar, uniformemente em d. Para d=a² com a polilogarítmico, segue

    || P_a/H-a^-2 ||_2 << T/a, P_a=sum_{p primo} log p W_n(a²p), (5)

pois a correção tem norma O(T²/sqrt N), menor que T/a. Em (4) não se fez nenhuma restrição a primos sobre d.

## 3. Economia de potência na frequência semiprima

Fixe ε=1/200 e P=floor(N^(1-ε)), congelado no bloco. Para p primo<=P, toda q prima com W_n(pq)>0 satisfaz q>p. Escreva S_p(n)=sum_{q primo} W_n(pq), A_p(n)=log(n²/p) asymp T. Então

    S_p/H -1/(p A_p) = (B_p/H-1/p)/A_p + O(T/N).

A remoção de potências próprias custa O(T²)/(H A_p); a troca de log q por A_p custa O(1/N) por primo no suporte e há O(H/p+1) inteiros disponíveis. Esses erros são pontuais. Multiplique por 2log p e some sobre p<=P. Pela norma (4) e Chebyshev/somação parcial sum_{p<=P} log p/sqrt p << sqrt P, sum log p<<P,

    || U_{<=P}(n)/H - sum_{p<=P} 2log p/(p log(n²/p)) ||_2
       << sqrt P + PT/sqrt N <<_ε sqrt P.                    (6)

A última absorção usa P<=N^(1-ε), logo N^(-ε/2) T->0. Não se usa h de suavização da etapa 114. A soma determinística é <=2log 2+O(1/T), pela forma de Mertens e soma parcial (114), pois P<=n. Para o restante U-U_{<=P}, aplique a cota PONTUAL da etapa 110, eq.(1), Q=1, σ=1/54<1/52, retendo só a=1 e η_n=1-log P/log n=ε+O(1/T). Como A(pq)=2log p>0 e η_n<=.1 para N grande,

    0 <= (U-U_{<=P})/H <= 108 ε+O(1/T)=0.54+O(1/T).

A margem 2-2log2-.54=0.07370563888... é estritamente positiva. Em qualquer janela U/H>=2, o erro em (6) é >=0.03 para N suficientemente grande, e Chebyshev dá (1). Mais geralmente, para qualquer limiar J>2log2 fixo, basta escolher ε>0 fixo com 108ε< J-2log2, ε<.1, para uma economia de potência correspondente. O mesmo argumento com uma perturbação o(1) no limiar dá a consequência para F_{Q_*} e min F_Q da 112, eqs.(1),(3),(4), para D fixo. A fronteira 110 é uma entrada interna relida, baseada em Granville–Ramaré, Erdős–Turán e crivo de Selberg; não a reprovamos integralmente nem a certificamos nesta rodada. A conclusão sobre U usa RH e 110, a extensão a F exige 112; não confundir com E_Q total.

## 4. Novo controle relativo do mínimo adaptativo R_Q

Seja Q0=Q_*(N), z seu maior primo, k0 seu número de fatores, S0=S(N). A etapa 82 pelo TNP dá z~δT, S(n)~S0~1/(z log z), uniformemente no bloco; k(n)>=k0, p_{k(n)}~z. Congele B=C/η, A=floor(Bz), C absoluta suficientemente grande (dependência em δ admitida), 1/L<=η<=1. Então A=O(zL), A<z² eventualmente, A>=p_{k(n)} e todos os primos q que entram em P_a para a<=A excedem n^δ. Em particular (q,Q)=1 para TODO Q admissível.

Cota inferior: para a primo<=A use b_a=min(a^-2,z^-2), x=a²P_a/H>=0 e P_a/H>=b_a(1-|x-1|), como na 83. O erro comum é D_-(n)=sum_{a primo<=A} b_a |a²P_a/H-1|. Pela (5),

    ||D_-||_2 << T sum_{a primo<=A} b_a a
       << T (1+log B)/log z.                                 (7)

De fato os a<=z contribuem <=π(z)/z=O(1/log z); os z<a<=A contribuem sum 1/a <<(1+log B)/log z por faixas diádicas e π(t)<<t/log t. Para qualquer Q<=n^δ, há no máximo k(n) fatores primos distintos, por produto mínimo dos primeiros primos. Retirar os k(n) maiores pesos b_a retira no máximo a soma dos primeiros k(n), e os demais são exatamente a^-2. Logo, simultaneamente para todos Q,

    R_Q/H >= sum_{p_{k(n)}<a<=A, a primo} a^-2 - D_-(n)
          >= S(n)-D_-(n)-O(S0/B+S0²).                        (8)

A última estimativa usa cauda de primos sum_{p>A}p^-2<<1/(A log A) e a diferença O(S0²) entre soma prima e produto de Euler residual. Prova desta última: se U=sum_{p>p_k} p^-2, soma sobre inteiros rugosos compostos é <=sum_{j>=2} U^j=U²/(1-U), por majorar a soma sobre multiconjuntos pela soma sobre sequências ordenadas de fatores, inclusive repetições. Não há união de eventos sobre Q.

Cota superior: para a<=A com (a,Q0)=1 e a>=2, a é necessariamente primo >z, pois A<z². Pela (5),

    ||D_+||_2 << T sum_{z<a<=A,a primo} 1/a
       << T (1+log B)/log z,
    D_+(n)=sum_{z<a<=A,a primo}|P_a/H-a^-2|.                  (9)

Como Q0 divide Q_*(n), vale para a soma parcial filtrada por Q_*(n), e o termo principal parcial é <=S(n). Potências próprias para a<=A custam O(A T²/H). Para a>A, use a cota ABSOLUTA da seção 3 da etapa 82 (rederivação): até a<=T^4, conte primos por Brun–Titchmarsh no intervalo de comprimento H/a², com altura limitada do kernel e log m<=O(T), obtendo O(H/a²) com constante absoluta. Potências próprias para todos esses a custam O(T^6). Acima de T^4 até n^(2/3), conte representações por H/a²+1; acima de n^(2/3), fixe m<=O(n^(2/3)), e o intervalo (n/sqrt m,(n+1)/sqrt m) contém no máximo um a. Peso O(T), logo cauda O(H/T³+n^(2/3)T). Mantendo (a,Q0)=1 até T^4, o majorante principal de a>A é O(H sum_{a>A,(a,Q0)=1}a^-2). A parte prima da soma é O(1/(A log A)) e a parte composta O(S0²) pelo argumento acima. Assim

    R_{Q_*}/H <= S(n)+D_+(n)+O(S0/B+S0²+T^-3+N^-1/3 T+T^6/N). (10)

Todas as caudas aqui são PONTUAIS, não erros em norma l² que teriam de ser multiplicados por sqrt N. Com C grande, os erros determinísticos em (8),(10) são <=η S(n)/2 uniformemente em 1/L<=η<=1, para N grande, pois S0~1/(z log z). Se qualquer razão em (2) falha, então D_- ou D_+ >η S(n)/2 (M<=R_{Q_*}/H e (8) para todos Q). Usando (7),(9), Chebyshev dá

    # exceções << η^-2 (z T)^2 (1+log B)^2
               <<_δ η^-2 T^4 (1+log(1/η))².

Isto prova (2). Não há troca indevida entre um erro uniforme de truncagem e uma norma global pequena. Para cada n fora do conjunto, R_Q/H >=(1-η)S(n) para TODOS os Q admissíveis, e R_{Q_*}/H <=(1+η)S(n).

## 5. Testes e fontes

Código rh_dilation_budget_test.js: corpo run executado duas vezes em V8, a segunda execução sobre a mesma função imediatamente antes da publicação. Testa a separação exata de pesos de potências, enumeração independente dos semiprimos com corte P=floor(N^.9) para tamanhos finitos (NÃO o expoente assintótico .995), cap uniforme por enumeração de subconjuntos e decomposição física de caudas. Os pesos log p são substituídos por p somente nos testes exatos de BigInt; dados de erro quadrático usam log real e ponto flutuante. Limites de potências testados com inteiros pequenos e raízes aproximadas apenas para iniciar a enumeração com folga. A decomposição geométrica de compostos rugosos foi testada numericamente em ponto flutuante com tolerância 1e-14. Não houve cálculo de zeros, teste da fórmula explícita infinita, execução Lean, ou certificação das assíntotas. A saída efetiva:

{
  "folds": 191488,
  "powerChecks": 2017553,
  "semiChecks": 1008,
  "capChecks": 147895,
  "tailChecks": 12,
  "physicalChecks": 4,
  "rows": [
    {
      "N": 16,
      "P": 12,
      "meanSquaredError": 0.02717201916355915,
      "maxError": 0.3691217499159327
    },
    {
      "N": 32,
      "P": 22,
      "meanSquaredError": 0.017508692745184008,
      "maxError": 0.27529814180987483
    },
    {
      "N": 64,
      "P": 42,
      "meanSquaredError": 0.011491414850009334,
      "maxError": 0.3200014449390004
    },
    {
      "N": 128,
      "P": 78,
      "meanSquaredError": 0.009369184616365264,
      "maxError": 0.34953566562177796
    },
    {
      "N": 256,
      "P": 147,
      "meanSquaredError": 0.00553877252084982,
      "maxError": 0.15977671533055904
    },
    {
      "N": 512,
      "P": 274,
      "meanSquaredError": 0.0031733527883503294,
      "maxError": 0.17829615599873816
    }
  ]
}

Fontes nesta rodada:
- Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, teorema 2 e eq.(1.12) p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf , página visualmente conferida.
- Conrey, Ghosh e Gonek, Simple zeros of the Riemann zeta-function, Proc. London Math. Soc. 76 (1998), 497–522, p.497, https://sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/simplezeros.pdf , fórmula de contagem conferida visualmente. Usamos somente essa fórmula clássica e o erro O(log T), não o resultado de simplicidade.
- Tao, 254A Supplement 3 (15/12/2014), exercício 47, https://terrytao.wordpress.com/2014/12/15/254a-supplement-3-the-gamma-function-and-the-functional-equation-optional/ , formulação suavizada da fórmula explícita. O cálculo da dilatação e da norma é rederivado na seção 2, com atenção à regularidade do kernel.
- Entradas internas 54, 82, 83, 110, 112, 114 conforme explicitado. O uso de RH classifica a dependência lógica, não reavalia a prova externa de Alpöge–Claude discutida na etapa 115.

## 6. Saldo

Economia de potência para grandes desvios do setor semiprimo e redução condicional da exceção relativa do orçamento ótimo de quadrados para polilogaritmos. Nenhuma dessas cotas elimina a última exceção. A escala pontual de R_Q da 82 permanece, e não obtivemos E_Q/H<2 em todas as janelas, nem transferimos o mecanismo automórfico localizado da 115. As constantes implícitas e o limiar efetivo não foram determinados. Uma cota assintótica em frequência não é um número efetivo de janelas ruins observadas. A prova em texto aguarda revisão independente; novidade científica não estabelecida. Legendre continua em aberto. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
