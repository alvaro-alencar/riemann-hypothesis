# Etapa 06 — Quarto momento, ressonância artificial e correlação assinada

10/12/2026. Pesquisa independente, continuidade da Etapa 05. Resultados em texto, não formalizados em Lean. A passagem da soma espectral aos primos assume RH; não foi demonstrada a conjectura de Legendre nem estabelecida originalidade científica. O espectro artificial abaixo não satisfaz necessariamente as relações aritméticas da zeta.

## 1. Um contramodelo para hipóteses baseadas apenas na contagem

**Proposição.** Existe um multiconjunto localmente finito de ordenadas positivas gamma, tendendo ao infinito, cuja contagem satisfaz

    N_*(T) = (T/(2pi)) log(T/(2pi e)) + O(1),

mas para uma sequência infinita de inteiros N,

    C_*(N) = sum_{gamma>0} sinc²(gamma L_N/2) cos(gamma u_N) >> N log N,

onde sinc(t)=sin(t)/t, L_N=log(1+1/N), u_N=log(N(N+1)). Consequentemente,

    sum_{N<=n<2N} |C_*(n)|^4 >> N^4 log^4 N

ao longo dessa sequência. A cota de quarto momento proposta na Etapa 05 não é consequência da contagem de zeros, nem mesmo se a contagem tem erro O(1), mais forte que o O(log T) usual. A soma converge absolutamente por contagem e decaimento quadrático. A demonstração abaixo não exige RH nem fala da existência de uma função L com essas ordenadas.

### Construção e demonstração

Seja F(t)=(t/(2pi))log(t/(2pi e)), crescente de 0 a infinito para t>=2pi e. Defina t_k pela solução única F(t_k)=k, k=1,2,... . A contagem inicial é floor(F(T)) para T>=2pi e.

Escolha N_j inteiros suficientemente grandes com N_{j+1}=N_j²; as bandas I_j=[N_j/log² N_j, N_j log² N_j] são então disjuntas, e suas separações tendem a infinito. Para cada t_k em I_j, substitua-o pela ordenada

    gamma_k = (2pi/u_{N_j}) round(t_k u_{N_j}/(2pi)).

Fora dessas bandas, conserve gamma_k=t_k. Contamos multiplicidades, inclusive eventuais colisões produzidas pelo arredondamento. Como log t_k ~ log N_j nas bandas, |gamma_k-t_k| <= pi/u_{N_j} = O(1/log t_k), com constante uniforme.

Para T grande, um ponto pode cruzar T apenas se |t_k-T| <= C/log T: de fato, o deslocamento é uniformemente limitado, logo t_k=T+O(1), e a estimativa anterior melhora o deslocamento para O(1/log T). O número de quantis nesse intervalo é O(1), pois F'(T)=(1/(2pi))log(T/(2pi))=O(log T). Assim a contagem perturbada difere da original por O(1), provando a primeira afirmação.

Fixe N=N_j. Todos os quantis originalmente em I_j foram arredondados para que cos(gamma_k u_N)=1. Logo suas contribuições são não negativas. Em particular, havia F(2N)-F(N)+O(1) >> N log N quantis em [N,2N], todos em I_j. Após arredondamento, gamma_k L_N/2 permanece num compacto de (0,pi) para N grande, por exemplo [1/4,3/2]; portanto sinc²(gamma_k L_N/2) é uniformemente minorada por uma constante positiva. Esses quantis sozinhos contribuem >> N log N.

Os demais quantis (originalmente fora de I_j), mesmo se perturbados em outras bandas, têm ordenadas <=2N/log² N ou >=N log² N/2 para N grande, em virtude do deslocamento uniformemente limitado. Pela contagem e pelas estimativas de cauda da Etapa 03, sua contribuição absoluta conjunta é O(N/log N). Conclui-se C_*(N)>>N log N. O termo n=N fornece a cota inferior do quarto momento. QED.

O mesmo espectro foi construído simultaneamente para infinitas escalas. Nos testes finitos, construímos separadamente cada escala, não simulamos a sequência infinita.

**Limitação essencial:** o contramodelo pode ter C_*(n) maior que o limite de positividade imposto pela fórmula explícita com pesos de von Mangoldt. Portanto, ele não é modelo de TODAS as propriedades conhecidas da zeta, nem contraexemplo à própria RH ou à conjectura de Legendre. A proposição exclui somente deduções que utilizem contagem, localização na linha e propriedades analíticas do kernel sem informação aritmética adicional. Não se conclui nada sobre a suficiência de RH combinada com outras identidades de zeta.

## 2. Redução do objetivo a um quarto momento contínuo localizado

Para N>=2, fixe T=N log²(2N). Defina

    P_T(t)=sum_{0<gamma<=T} exp(i gamma t),
    Z_n^T=sum_{0<gamma<=T} sinc²(gamma L_n/2) exp(i gamma u_n).

As ordenadas nesta seção são as REAIS da zeta, contadas com multiplicidade. Para N<=n<2N, a tenda dá a identidade exata

    Z_n^T = (1/L_n) integral_{2log n}^{2log(n+1)}
             (1-|t-u_n|/L_n) P_T(t) dt.

A medida ponderada é de probabilidade. Jensen para |z|^4, 1/L_n<=n+1<=2N e a disjunção dos interiores dos intervalos dão

    sum_{N<=n<2N}|Z_n^T|^4
      <= 2N integral_{2log N}^{2log(2N)} |P_T(t)|^4 dt.

Não precisamos estimar derivadas nem aplicar a amostragem de alta frequência da Etapa 05: a tenda absorve todo o espectro truncado numa média local.

Além disso, uniformemente nesse bloco,

    |Z_n-Z_n^T| << n² log(2T)/T << N/log N = o(N),

por contagem e decaimento quadrático. Para n suficientemente grande, uma janela sem primo implica C(n)=Re Z_n>=n/3 (Etapas 03 e 05, sob RH). Para N grande o resto acima é <=N/12, logo uma eventual falha implica |Z_n^T|>=N/4. Portanto a hipótese

    integral_{2log N}^{2log(2N)} |P_{N log²(2N)}(t)|^4 dt = o(N³)

é suficiente para Legendre assintótica: se houvesse exceção no bloco, a integral seria >=N³/512. Em particular, uma cota O(N² log^A(2N)), A fixo, serviria. Isso demonstra a transferência condicional; NÃO demonstra a hipótese. Também não implica automaticamente o quarto momento do espectro INFINITO na ordem N³ log^A pela cota de cauda utilizada. A cauda é pequena pontualmente para a finalidade de excluir exceções.

## 3. Forma exata em quatro zeros e o problema dos sinais

Defina o momento gaussiano, centrado em 2log N,

    G_N = integral_R exp(-(t-2log N)²/2) |P_T(t)|^4 dt, T=N log²(2N).

Na janela [2log N,2log(2N)] o peso é >=exp(-2(log 2)²)>0. Portanto G_N=o(N³) é outro alvo suficiente para o resultado assintótico acima.

Expandindo a soma finita e usando a transformada da gaussiana, obtemos

    G_N = sqrt(2pi) sum_{0<gamma_i<=T, i=1..4}
              exp(-Delta²/2) cos(2log N * Delta),
    Delta = gamma_1 + gamma_2 - gamma_3 - gamma_4.

A parte imaginária cancela por permutação dos pares. G_N>=0, mas as parcelas individuais têm sinal. Esta identidade isola o problema aritmético: controlar as correlações aditivas de quatro zeros COM a fase centrada em 2log N, não somente contar coincidências.

### A contagem bruta de quase coincidências não pode atingir a meta

Se M=N_zeta(T)~(T/(2pi))log T, existem M² pares ordenados (gamma_i,gamma_j). Distribua suas somas em intervalos semiabertos de largura 1, cobrindo [0,2T]. Escreva b_r para suas contagens, com O(T) classes. Cauchy–Schwarz implica

    sum_r b_r² >= M^4/(floor(2T)+1) >> T³ log^4 T.

Cada par de pares na mesma classe tem |Delta|<1, logo exp(-Delta²/2)>=exp(-1/2). Assim a soma gaussiana SEM a fase, obtida ao majorar cos por 1 termo a termo, é >=c T³ log^4 T. Em T=N log²(2N) essa ordem excede N³. Isso vale para os zeros reais, independentemente de correlações finas ou de multiplicidades. Não se deve interpretar a contagem O(T² log^A T) de quase coincidências em escala 1 como um alvo plausível; ela é impossível. Uma cota superior assinada precisa capturar o cancelamento, não apenas separar diagonais.

O alvo o(N³) para G_N não foi obtido. A forma gaussiana é uma reformulação suficiente do gargalo, não uma nova estimativa sobre a zeta.

## 4. Comparação com o lado aritmético e literatura

Uma via direta alternativa ilustra a mesma barreira. Seja theta(x)=sum_{p<=x} log p. Se houver uma janela sem primo para n em [N,2N), então, para x em [n²,n²+N/2], temos theta(x+N)-theta(x)=0: os subintervalos estão contidos em (n²,(n+1)²), salvo o extremo inicial n², que não é primo. Isso força

    integral_{N²}^{4N²} |theta(x+N)-theta(x)-N|^4 dx >= N^5/2

por cada janela vazia, e os intervalos de x usados são disjuntos. Assim uma cota o(N^5) para essa integral (por exemplo O(N^4 log^A N)) exclui todas as exceções assintoticamente. Uma hipótese análoga para psi também basta: em cada janela, a massa de potências próprias é O(log n log log n), conforme a Etapa 03, desprezível diante de N. Esta é uma aplicação elementar do método de momentos, não um resultado original.

Referências consultadas:
- H. L. Montgomery e K. Soundararajan, Primes in short intervals (2004), https://arxiv.org/abs/math/0409258 : evidência de distribuição normal para psi(x+H)-psi(x), variância da ordem H log(X/H), em intervalos de comprimento intermediário. Não atribuímos a esse artigo uma prova incondicional ou sob RH isolada do quarto momento requerido.
- D. Bazzanella, Primes between consecutive squares, Archiv der Mathematik 75 (2000), 29–34, https://doi.org/10.1007/s000130050469 : conjuntos excepcionais e condições adicionais sobre a integral de Selberg; trabalho anterior de Goldston obtém Legendre a partir de uma versão forte da conjectura de correlação de pares.
- D. Bazzanella, Prime numbers between squares (2004), https://iris.polito.it/handle/11583/2496963 : prova condicional mediante hipótese mais específica sobre a integral de Selberg.
- D. Bazzanella, Conditional results about primes between consecutive powers (2013), Riv. Mat. Univ. Parma 4, 61–69, https://iris.polito.it/handle/11583/2497983 : contextualiza a prova condicional de Goldston e as condições de Bazzanella.

Não confundir uma conjectura de correlação local (por exemplo, distribuições normalizadas de espaçamentos) com as estimativas quantitativas uniformes de Selberg que aparecem nesses resultados. Tampouco afirmamos que correlação de quatro pontos seja necessária em toda demonstração de Legendre: ela é um caminho suficiente de nosso esquema. A literatura já oferece outros caminhos condicionais, inclusive via segundo momento refinado.

## 5. Experimento reproduzível

    python research/esmeralda/fourth_moment_test.py --test
    python research/esmeralda/fourth_moment_test.py

Executado localmente em 10/12/2026 com NumPy 2.3.5 e SciPy 1.17.0. Cinco testes aprovados, 0.085 s: inversão dos quantis via Lambert W, alinhamento e discrepância da contagem, identidade de tenda/Jensen, identidade gaussiana em quatro ordenadas e limite de contagem de pares. Os testes usam dados artificiais e aritmética flutuante, não verificação certificada da zeta.

Cada linha é um espectro finito artificial independente, cortado em 2n log² n. A discrepância numérica da contagem foi calculada nos pontos originais e perturbados, em relação a F(t), não à contagem real de zeros de zeta.

| n | ordenadas | C base/n | C alinhado/n | C alinhado/(n log n) | discrepância máx. |
|---:|---:|---:|---:|---:|---:|
|64|1714|0.10939509|1.26888366|0.30510203|1.00000000|
|128|5626|0.01481616|1.62902834|0.33574159|1.00000000|
|256|17104|0.09197815|1.98527451|0.35801821|1.00000000|
|512|49185|0.01926632|2.33768595|0.37472977|1.00000000|
|1024|135601|0.01132620|2.69413660|0.38868175|1.00000000|
|2048|361647|0.00589636|3.04408729|0.39924451|1.00000000|

Nenhuma cauda infinita foi certificada numericamente. O resultado assintótico do contramodelo segue da prova em texto da seção 1. O hash Git local do código executado é 11a9665f74db94d19f3f44a668985e046861e66a.

## 6. Decisão para a próxima etapa

Comparar quantitativamente o critério de momento de Bazzanella/Goldston e o momento gaussiano assinado com as identidades de somas aritméticas do upstream. Investigar se a comparação de covolumes pode fornecer uma desigualdade LOCAL ou de incrementos correlacionados, e não somente o erro global. Priorizar uma proposição com ganho real de escala. Se não encontrarmos um mecanismo novo para o cancelamento, não continuar apenas reformulando a mesma condição.

Status: main intacta; nenhum PR upstream, gasto ou alteração na prova de Alpöge. Lean/Lake indisponíveis localmente. Formalização e auditoria independente dos teoremas de RH continuam pendentes. Não há reivindicação de contribuição original validada ou de prova de Legendre.
