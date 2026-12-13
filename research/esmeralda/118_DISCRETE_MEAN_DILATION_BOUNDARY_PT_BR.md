# Etapa 118 — Segundo momento discreto de Bui–Florea–Milinovich e fronteira da agregação assinada

13/12/2026. HEAD inicial 9c38d486a093dfad6cc66e740e2bf9d5162ba925 (117), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 116–117, 110, partes de 84, 96, 108–109. Retiramos a perda logarítmica de amostragem da 117 usando um teorema publicado sobre polinômios de Dirichlet nos zeros, com corte ligeiramente menor. Os resultados de frequência são deduções sob RH; a obstrução algébrica da seção 5 é incondicional. Nenhuma demonstração de RH ou Legendre, nem reivindicação de originalidade científica.

## 1. Resultados

Mantenha X=n², H=2n+1, W_n(t)=30v²(1-v)² com v=(t-X)/H em [0,1], zero fora, U(n)=sum_{X<pq<(n+1)²,p<q}2log p W_n(pq). Escreva L=log N, l=log log N (N suficientemente grande). Sob RH existem C,C' absolutos tais que

    sum_{N<=n<2N} (|U(n)/H-2log2|-C l/L)_+² <= C' L².     (1)

Portanto para qualquer tolerância fixa η>0 há O_η(log² N) exceções, e para η>=2C l/L a cota é O(η^-2 L²). Isto melhora a cota O_η(log³ N) da 117 em frequência para tolerância fixa. NÃO domina o resultado inteiro da 117, pois o piso determinístico de (1) é O(l/L), maior que seu O(1/L). Pela equivalência pontual da 112, para cada D0>0 fixo, min_{Q<=n^D0} F_Q/H e F_{Q_*}/H também têm O_{D0,η}(log² N) exceções para tolerância fixa, sem afirmar equivalência em precisão arbitrária.

Para o primorial Q_*(n)=maior primorial <=n^δ, 0<δ<=10^-4 fixo, S(n)=C_{Q_*}-1, C_Q=sum_{(a,Q)=1}a^-2, R_Q como na 116 (massa das dilatações a², a>=2), temos, sob RH,

    #{N<=n<2N: |R_{Q_*}/(H S(n))-1|>η}
           <<_δ η^-2 L³ l,      1/l<=η<=1.                 (2)

Isto economiza um log log N frente à 117, sem alterar a cota comum para o mínimo adaptativo da 116. Não há cota pontual nova para a totalidade de E_Q.

## 2. Lema geral para dilatações com coeficientes complexos

Fixe c_d no bloco N<=n<2N, com suporte d<=D<=N/log N, D inteiro. B_d(n)=sum_m Λ(m)W_n(dm), A=sum |c_d|²/d, P(t)=sum c_d d^(-1/2-it). Sob RH,

    ||sum_d c_d (B_d/H-1/d)||_{l²(N<=n<2N)}
             << L sqrt(A).                                 (3)

Norma não normalizada. Ao contrário do argumento de amostragem da 117, não há fator sqrt(log(2D)). A entrada primária é Bui–Florea–Milinovich, Negative discrete moments of the derivative of the Riemann zeta-function, Bull. London Math. Soc. 56 (2024), 2680–2703, Teorema 3.1, DOI 10.1112/blms.13092, consultado no texto integral HTML https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.13092 . Para V>1, D>=2, sob RH, esse teorema afirma

    sum_{0<γ<=V}|P(γ)|²
      = N_zeta(V) A - (V/pi) Re sum_{kd<=D} overline(c_{kd}) c_d Λ(k)/(kd)
           + O(D log²(DV) A).

A soma é sobre zeros contados com multiplicidade. Para coeficientes reais não negativos a contribuição principal fora da diagonal tem sinal não positivo. Para coeficientes complexos arbitrários, inclusive assinados, o módulo da soma fora da diagonal é <=

    (1/2) sum_{kd<=D} Λ(k) (|c_{kd}|²+|c_d|²)/(kd)
      <= (A/2)[log D+sum_{k<=D}Λ(k)/k] << A log(2D).

A primeira parcela usa sum_{k|m}Λ(k)=log m; a segunda usa a cota harmônica de Mangoldt (basta O(log D), segue de floor(D/k)>=D/(2k) e sum Λ(k)floor(D/k)=log(D!)). Não há hipótese de positividade do coeficiente na aplicação geral. Para suporte com Ω(d) fixo, inclusive primos ou quadrados de primos, a soma fora da diagonal é exatamente ZERO: k>=2 aumenta Ω e Λ(1)=0. Para D=1, P é constante e o lema segue diretamente da contagem de zeros.

Para V>=N e D<=N/L, D log²(2DV)<<V log(2V): use log(2DV)<=2log(2V) e a monotonicidade decrescente de log(2V)/V para V>=N. Pela contagem N_zeta(V)<<V log(2V), o teorema dá

    sum_{|γ|<=2V}|P(γ)|² << V log(2V) A.                   (4)

O lado negativo segue aplicando o mesmo teorema aos coeficientes conjugados; não se presume P(-t)=overline(P(t)) para coeficientes complexos. Se fosse necessário incluir ordenada zero, sua contribuição seria <=D A por Cauchy; de fato ζ não tem zero real não trivial na faixa. Nenhuma aproximação por espaçamentos aleatórios.

Transfira (4) pelas identidades da 116–117, explicitando a energia: com g_n(v)=e^(v/2) W_n(e^v), a fórmula explícita RH dá o erro espectral agregado antes de dividir por H como -sum_γ P(γ) integral g_n(v)e^(iγv)dv mais zeros triviais. A estimativa de linhas em intervalo fixo de comprimento limitado, provada na 117 por majorante suave e contagem unitária de zeros, é integral |sum_{|γ|<=2V} b_γ e^(iγv)|² << log(2V) sum |b_γ|². Os suportes de g_n são disjuntos nos interiores, ||g_n||²_2<<N, ||g_n''||²_2<<N^5. Para |γ|<=N, Cauchy em cada suporte e (4) dão energia << N² L² A. Para V<|γ|<=2V, V=2^j N, duas integrações por partes (g_n,g_n' nulos nas fronteiras) e (4) dão energia <<N^5 V^-3 log²(2V) A. Some as NORMAS das bandas; a série geométrica com fator L+j converge com ordem L. Os zeros triviais antes da normalização custam O(sum |c_d| d²/N^5); por Cauchy esta soma de coeficientes é <<sqrt(A) D³. A norma normalizada dos triviais é <<sqrt(A) N^-5/2, como na 117. Assim resulta (3).

Esta dedução conserva sinais, não é um novo teorema de valores médios sobre zeros. A perda logarítmica removida é a da amostragem do polinômio nos zeros; a perda da desigualdade de linhas permanece. Para D=N, o erro geral do Teorema 3.1 não dá (4) diretamente. Não estendemos (3) a D=N sem perda.

## 3. Setor semiprimo

Congele D=floor(N/log N) para N grande. Para p<=D e n>=N, qualquer q primo com W_n(pq)>0 tem q>p. Como na 117, escreva

    c_p(n)=2log p/(2log n-log p)
          =2 sum_{j>=1} (L/log n)^j (log p/(2L))^j.

Para cada j congele c_{p,j}=(log p/(2L))^j. A energia A_j=sum_{p<=D}|c_{p,j}|²/p<<4^-j, porque log p/(2L)<=1/2 e sum_{p<=N}log² p/p<<L². Aplique (3) e some as normas com fatores de supremo <=2, obtendo

    ||sum_{p<=D} c_p(n)(B_p/H-1/p)||_2 << L.              (5)

A dependência em n não foi passada por dentro do teorema como se fosse coeficiente fixo. Pela soma parcial de Mertens, sum_{p<=N}c_p(n)/p=2log2+O(1/L) uniformemente no bloco, como na 117. Retirar D<p<=N custa <=2sum_{D<p<=N}1/p<<l/L, usando sum log p/p=log x+O(1) e log D~L.

A substituição do log q por log(n²/p) na convolução prima custa O(1) antes de normalizar, pelo erro por termo O(1/N) e a unicidade de cada semiprimo. Potências próprias de q na convolução custam O(N^(2/3)L²) antes de normalizar, exatamente como a contagem da 117 (restringir p<=D só reduz essa massa positiva). Para explicitar: m=q^e>=N, cada m permite O(1) p; e>=3 dá O(N^(2/3)L) representações; e=2 com q<=N^(2/3) dá O(N^(2/3)); e=2 com q>N^(2/3) implica p<4N^(2/3), e fixado p há no máximo um q no intervalo (n/sqrt(p),(n+1)/sqrt(p)). Cada peso custa O(L).

Para a cauda p>D use a estimativa pontual incondicional da 110, eq.(1), com Q=1, a=1 e eta=1-log D/log n=O(l/L). Neste setor A(pq)=2log p>0, e portanto a soma restante U-U_{<=D} é O(H l/L) em todas as janelas, sem multiplicar esse erro por sqrt N. A entrada 110 foi relida, não integralmente reprovada. Combinando,

    |U/H-2log2| <= |sum_{p<=D}c_p(n)(B_p/H-1/p)|+C l/L.

A parte positiva, (5) e Chebyshev provam (1). A transferência de frequência fixa a F_Q usa a equivalência da 112, sem assumir a validade do lema recíproco assinado 105–108. Não se presume a validade de uma aproximação normal para U.

## 4. Orçamento de quadrados próprios

Repita a construção do primorial nas etapas 116–117. Seja z o maior primo de Q_*(N), S0=S(N)~1/(z log z), z~δ L, e A_cut=floor(K z/η), K suficientemente grande e fixo. A_cut<z² e A_cut²<=N/log N para N grande, uniformemente em 1/l<=η<=1. O orçamento log Q_*(n)<=δ log n varia em intervalo de largura δ log2; os saltos entre primoriais na faixa têm largura >=log z, logo no máximo duas máscaras fixas Q_j. Para cada máscara, os a>=2 coprimos de Q_j com a<=A_cut são primos a>z_j. Tome d=a², c_d=1 nessas posições e 0 nas outras. Então A=sum_{a>z_j,a<=A_cut,a primo}a^-2<=S0; por (3),

    ||sum_{z_j<a<=A_cut,a primo}(B_{a²}/H-a^-2)||_2²
          << L² S0.

A norma é avaliada no bloco inteiro antes de escolher a máscara. O termo principal é centralizado na máscara efetivamente usada. Remover potências próprias e controlar a cauda PONTUAL custa as mesmas quantidades que na 117 (seção 4, usando 116): O(S0/B+S0²+L^-3+N^-1/3 L+L^6/N+A_cut L²/N), B=K/η. Pelo tamanho de S0 e escolha de K, o total determinístico é <=η S(n)/2 para N suficientemente grande. Não se multiplica o erro por sqrt N. Chebyshev e união de duas máscaras dão O(η^-2 L²/S0)=O_δ(η^-2 L³ l). Isso prova (2). O mínimo adaptativo em todos os Q continua sujeito ao erro absoluto da seção 4 da 116: não aplicamos (3) a uma máscara escolhida arbitrariamente de acordo com n.

## 5. Por que uma extensão direta aos setores pares superiores não funciona

A vantagem de (3) é permitir sinais e não apenas o suporte primo. Porém a decomposição que escolhe o MAIOR primo como cofactor von Mangoldt tem uma obstrução algébrica exata. Seja t inteiro não quadrado em (n²,(n+1)²) de paridade de Liouville par, cujo núcleo livre de quadrados tenha >=4 primos de expoente ímpar. Se o maior primo q de t exceder n, então q>=n+1, seu expoente é exatamente 1 (q²>= (n+1)²), e m=t/q<n+1, logo m<=n. Os divisores de t até n são precisamente TODOS os divisores de m. O polinômio exponencial finito

    G_m(s)=sum_{d|m}λ(d)d^s=prod_{p^e||m}sum_{j=0}^e(-1)^j p^(js)

tem zero de ordem pelo menos 3 em s=0, pois pelo menos três primos de m têm expoente ímpar. Em particular G_m(0)=G'_m(0)=0. Assim o coeficiente centrado da 35 é

    A(t)=log(t) G_m(0)-2G'_m(0)=0.

A conclusão vale também para repetidos. Consequentemente todo t com A(t)≠0 neste setor possui maior primo q<=n, e seu complementar t/q>n. Mesmo selecionando outro fator primo (menor que q), o complementar continua >n. Se se tentasse escrever a parcela como soma sobre d<=N/log N de c_d Λ(q) W_n(dq) com q PRIMO, todas as contribuições não nulas desse setor estariam fora do alcance. Não confundimos Λ em potências próprias com q primo; elas requerem tratamento próprio e não fornecem por si a decomposição desejada. Isto explica por que melhorar indefinidamente o segundo momento das dilatações CURTAS não fecha o setor par >=4. Não afirmamos impossibilidade de outro esquema que combine blocos ou uma identidade assinada com divisores longos. A observação é consequência elementar da identidade de Liouville e não reivindica novidade frente às etapas anteriores/literatura. Próxima linha fundamentada: controlar os complementares d>n com estrutura bilinear, preservando cancelamento, em vez de estender formalmente (3) para esse setor.

## 6. Testes, evidências e limites

Código discrete_mean_dilation_test.js, corpo run efetivamente executado duas vezes em V8; a segunda execução imediatamente anterior à publicação do mesmo código. Verifica a identidade de Mangoldt, a desigualdade fora da diagonal com coeficientes complexos sintéticos (72 casos), os suportes com Ω fixo, a convolução semiprima truncada e máscaras finitas de quadrados primos. A anulação da seção 5 é testada em aritmética inteira EXATA BigInt, comparando numerador e denominador de exp(A(t)); inclui fatores repetidos. As comparações de pesos logarítmicos e coeficientes complexos são flutuantes com tolerância declarada. Não simulamos os zeros reais nem a estimativa assintótica do Teorema 3.1. As escalas finitas pequenas e o orçamento n² no teste das máscaras não representam a faixa assintótica δ. A massa da cauda observada ainda é grande nesta escala, portanto NÃO constitui validação do erro O(l/L). O ganho de frequência vem da dedução analítica sob RH, não da regressão numérica.

Saída:
{
  "divisorChecks": 4095,
  "offdiagChecks": 72,
  "antichainChecks": 216,
  "windows": 1008,
  "semiprimes": 219511,
  "powerPairs": 1300,
  "foldChecks": 16560,
  "identityChecks": 1008,
  "vanishingChecks": 53988,
  "vanishingRepeated": 7466,
  "squareMasks": 1008,
  "maxIdentityError": 8.881784197001252e-16,
  "rows": [
    {
      "N": 16,
      "D": 5,
      "rmsTruncated": 0.08545810122095757,
      "rmsFull": 0.6051917691571286,
      "maxTail": 0.8212380784946811,
      "meanCenter": 0.40634582111273565
    },
    {
      "N": 32,
      "D": 9,
      "rmsTruncated": 0.06742430268367759,
      "rmsFull": 0.4448604202947144,
      "maxTail": 0.8261664439086754,
      "meanCenter": 0.41505112948799633
    },
    {
      "N": 64,
      "D": 15,
      "rmsTruncated": 0.07047532626513492,
      "rmsFull": 0.3852846536593435,
      "maxTail": 0.799839418542542,
      "meanCenter": 0.4657463953948405
    },
    {
      "N": 128,
      "D": 26,
      "rmsTruncated": 0.06451611604883771,
      "rmsFull": 0.3251680505531552,
      "maxTail": 0.770468929311873,
      "meanCenter": 0.5139480548898986
    },
    {
      "N": 256,
      "D": 46,
      "rmsTruncated": 0.05097107170371585,
      "rmsFull": 0.28911358669287207,
      "maxTail": 0.7460417071745863,
      "meanCenter": 0.5626122116462835
    },
    {
      "N": 512,
      "D": 82,
      "rmsTruncated": 0.03924625522190182,
      "rmsFull": 0.24844258779333117,
      "maxTail": 0.7035466397443574,
      "meanCenter": 0.6070560144888852
    }
  ]
}

Fonte principal nova: Bui, Florea e Milinovich, Teorema 3.1 (2024), texto integral HTML no DOI acima, inclusive a prova e a convenção de sinais conferidas. A outra entrada, fórmula explícita e estimativas de linhas, está na 116–117, e a fronteira pontual na 110. Consultamos também Carneiro, Chandee, Milinovich, Bounding S(t) and S_1(t) on the Riemann hypothesis, arXiv:1309.1526, Teorema 2 (texto recuperado na busca), que permitiria refinar a amostragem da 117; não precisamos desse refinamento após adotar o Teorema 3.1 de Bui–Florea–Milinovich. Não examinamos uma eventual prova mais forte de segundo momento para polinômios de suporte primo em comprimento D=N.

Decisão: a transferência polilogarítmica curta agora tem uma economia adicional de log N para os semiprimos e de log log N para o primorial. Mantemos as cotas da 117 para tolerâncias menores; a comparação é para tolerâncias fixas. A extensão aos setores superiores por dilatação curta de um único primo foi diagnosticada, não realizada. Ainda não temos cota pontual E_Q/H<2, melhoria pontual do R_Q, eliminação de exceções, limiar efetivo, formalização Lean ou revisão independente. Dependência lógica de RH explícita, sem nova auditoria da alegada prova externa. Não declaramos Legendre nem RH demonstradas. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
