# Etapa 33 — Semiprimos em quase todas as janelas e estabilidade da norma bilinear sob remoções esparsas

10/12/2026. Segunda iteração da rodada após a Etapa 31. Resultados em texto, sem formalização Lean. A assíntota de semiprimos usa RH via Etapa 32; o lema matricial de estabilidade é incondicional. Não é uma prova de Legendre, de RH, nem uma reivindicação de originalidade.

## 1. Assíntota por faixa de fatores, sob RH

Fixe 0<a<b<=1 e W_n como na Etapa 32. Seja T_{a,b}(n) a soma de W_n(pq) sobre primos distintos p<q com n^a<p<=n^b e n²<pq<(n+1)². Seja u_n=H_n/(2 log n). Para qualquer epsilon>0, sob RH, fora de O_{a,b,epsilon,w}(N^epsilon) janelas N<=n<2N, vale uniformemente

    T_{a,b}(n)/u_n = log[b(2-a)/(a(2-b))]+O_{a,b,epsilon,w}(1/log N).

Em particular a razão converge ao valor macroscópico da composição dos semiprimos em quase todas as janelas, mesmo para faixas intermediárias. Não se prova a mesma cota em cada n.

Prova: escolha o vetor fixo para o bloco

    alpha_p=1/(2-log p/log N) para p primo<=2N, e alpha_r=0 nos demais r.

Para N grande os coeficientes são positivos e limitados, com Q=O(log N), suficiente. Pela proposição maximal da Etapa 32 para f=Lambda e pelo mesmo Chebyshev da sua seção 5, fora de O(N^epsilon) janelas,

    sum_{n^a<p<=n^b} alpha_p sum_m Lambda(m) W_n(pm)
       =H_n sum_{n^a<p<=n^b} alpha_p/p+O(H_n N^(-epsilon/8)),

reduzindo epsilon<=1 se necessário. A soma principal é O_{a,b}(H_n), por Mertens.

Como p<=n, qualquer m com W_n(pm)>0 tem m>n. Para m=q primo, p<q e

    alpha_p log q = log N + O(1)

uniformemente, pois log q=2 log n-log p+O(1/n) e log(n/N)=O(1). A soma de potências próprias m=q^k, k>=2, pode ser retirada com erro o(H_n/log N) uniformemente: m<=O(N^(2-a)), há O(N^(1-a/2) log N) potências candidatas (contar separadamente expoentes 2 a O(log N)), e para cada m>n há O(1) inteiros p no intervalo de comprimento H_n/m. Cada contribuição pesa O_w(log N). Logo o erro é O_{a,w}(N^(1-a/2) log² N). A não negatividade do peso e dos alpha implica T_{a,b}(n)=O(H_n/log N) nas janelas não excepcionais pela cota acima. Portanto

    T_{a,b}(n) log N/H_n
       =sum_{n^a<p<=n^b} 1/[p(2-log p/log N)] + O(1/log N).

O segundo teorema de Mertens, sum_{p<=y}1/p=loglog y+C+O(1/log y), seguido de soma parcial com o peso suave 1/(2-t), mostra que a soma à direita é

    integral_a^b dt/[t(2-t)] + O_{a,b}(1/log N).

Os limites móveis log(n^a)/log N e log(n^b)/log N diferem de a,b por O(1/log N), e a densidade é limitada no intervalo. Multiplique por 2 log n/log N=2+O(1/log N). Integrar 2/[t(2-t)] prova o enunciado. Esta prova não usa o crivo superior da Etapa 30, e não melhora seu resultado incondicional e pontual. A originalidade da aplicação a estas janelas não foi estabelecida.

## 2. Teste de resistência: remoção de infinitas janelas

Queremos saber se o novo controle maximal é suficiente, considerado isoladamente, para excluir uma lacuna. O seguinte resultado responde negativamente na classe de sequências de pesos abstratas.

**Lema (incondicional).** Fixe f(m) com 0<=f(m)<=C log(2m). Apague seus pesos em todos os intervalos abertos (A_j²,(A_j+1)²), A_j=2^j, j>=2, obtendo f*. Para N>=2 e quaisquer coeficientes complexos alpha_r, r<=2N, vale

    sum_{N<=n<2N} max_I |sum_{r em I} alpha_r
                            sum_m (f(m)-f*(m)) W_n(rm)|²
        <<_{C,w} N² log²(2N) sum_{r<=2N}|alpha_r|²/r.

O máximo é sobre todos os intervalos I em [1,2N]. A conclusão vale inclusive para subconjuntos arbitrários I, por positividade. Não se pressupõe RH nem propriedades multiplicativas de f.

## 3. Prova geométrica e teste de Schur

Defina a matriz de perdas não negativas

    Delta(n,r)=sum_m [f(m)-f*(m)] W_n(rm),
    M(n,r)=sqrt(r) Delta(n,r).

Para r<=2N, n em [N,2N), a condição W_n(rm)>0 deixa O(N/r+1)=O(N/r) inteiros m, todos <=4N². Logo

    M(n,r) <<_{C,w} (N/sqrt(r)) log(2N).

Para estimar o suporte, divida r em blocos diádicos R<=r<2R, R<=2N. Se um m apagado da janela de A=2^j contribui, então

    n²<r(A+1)²,  r A²<(n+1)².

Em particular A+1<<N/sqrt(R) e A>>N/sqrt(R), com constantes absolutas, pois A>=4. Assim há apenas O(1) escolhas de A no bloco de r. Para r fixo e um desses A, os n candidatos estão no intervalo

    sqrt(r) A-1 < n < sqrt(r)(A+1),

de comprimento O(sqrt(R)). A soma de cada coluna da matriz M é portanto O(N log(2N)).

Para n fixo e A admissível, os r candidatos estão no intervalo

    n²/(A+1)² < r < (n+1)²/A².

Seu comprimento é O(N/A²+N²/A³)=O(R/N+R^(3/2)/N). Como R>=1, há O(1+R^(3/2)/N) inteiros r nessa faixa. Consequentemente a soma de uma linha no bloco R é

    << (N/sqrt(R)+R) log(2N).

Somando R diádico, ambas as séries geométricas são O(N), logo a soma de qualquer linha da matriz inteira é O(N log(2N)). Estes limites não dependem do número total de janelas apagadas.

O teste de Schur para matrizes de entradas não negativas dá

    ||M||_{l²->l²}² <= (max_n sum_r M(n,r)) (max_r sum_n M(n,r))
                     << N² log²(2N).

A prova é Cauchy–Schwarz ponderada em cada linha, seguida da soma das colunas. Para o máximo, use em cada n

    max_I |sum_{r em I} alpha_r Delta(n,r)|
       <= sum_r |alpha_r| Delta(n,r)
       = sum_r (|alpha_r|/sqrt(r)) M(n,r).

Aplicar a norma ao vetor |alpha_r|/sqrt(r) prova o lema. A mesma demonstração se aplica a janelas apagadas com bases em uma sequência lacunária de razão pelo menos 2, mas só usamos potências de 2.

## 4. Consequência lógica: preservação de TODA a estimativa maximal

Aplique o lema a f=Lambda, de forma que f* possui zero peso em infinitas janelas entre quadrados. Sob RH, a Etapa 32 dá a estimativa de energia maximal para Lambda, com termo principal H_n sum_{r em I} alpha_r/r. A desigualdade triangular em l², usando o máximo dos dois termos, mostra que f* satisfaz a MESMA família de desigualdades, com o MESMO termo principal:

    sum_n max_I |sum_{r em I} alpha_r sum_m f*(m) W_n(rm)
                   - H_n sum_{r em I} alpha_r/r|²
       <<_{epsilon,w} N^(2+epsilon) sum_{r<=2N}|alpha_r|²/r

para todo epsilon>0 e para todos os vetores fixados por bloco. O lema de estabilidade custa N² log² N, absorvido em N^(2+epsilon). Vale simultaneamente para todos os vetores no sentido de uma desigualdade de norma com constante comum, não apenas uma escolha de alpha ou uma quantidade finita de correlações.

**Escopo:** f* não é a função de von Mangoldt dos inteiros reais. Não se afirma que sua série de Dirichlet mantenha a identidade -zeta'/zeta ou a multiplicatividade/Euler da sequência original. Não é contraexemplo a Legendre ou prova de insuficiência lógica de RH. A conclusão é que a família de estimativas bilineares maximais, considerada apenas como desigualdades de norma, não impede lacunas isoladas em pesos abstratos. É uma extensão local e bilinear do tipo de obstrução das Etapas 11 e 14, não uma impossibilidade geral de abordagens bilineares.

Se f* é zero na janela n=N=2^j e alpha_1=1 (demais zero), a discrepância vale exatamente -H_n, cuja contribuição ao segundo momento é da ordem N². Por isso a escala N^(2+epsilon) admite tal defeito. Uma cota o(N²) para esse vetor excluiria a lacuna, mas não foi demonstrada nem se deve presumir que seja a escala normal das flutuações. O projeto precisa de informação que não seja preservada por esta remoção: um argumento efetivo de grandes desvios, um controle espectral realmente pontual ou uma desigualdade aritmética que utilize a relação exata entre Lambda e os demais coeficientes.

## 5. Testes reais e diagnóstico numérico

Arquivo research/esmeralda/bilinear_window_test.py (Python e NumPy).

    python research/esmeralda/bilinear_window_test.py --test
    python research/esmeralda/bilinear_window_test.py

Execução real local: 8/8 testes aprovados, 0.047 s. Verificados a partição diádica de intervalos e a desigualdade maximal em frações exatas; a identidade bilinear em frações; os suportes e contagens inteiras da remoção comparados com força bruta em blocos pequenos; o limite geométrico de multiplicidade das potências próprias; a geometria de semiprimos e o valor das integrais. Os testes matriciais e gaussianos foram feitos em ponto flutuante, com tolerâncias ou constantes conservadoras, não certificação de limites assintóticos. Hash Git do arquivo realmente executado: 065f840dba649b0c1c71f2cd707f6ac13dd57a85.

Crivo até 4*1024²=4.194.304. Analisadas 1.984 janelas nos cinco blocos disjuntos N=64,128,256,512,1024. Kernel beta(3,3). Para as duas faixas de semiprimos usamos comparações inteiras p^4>n, p^4<=n³ e p²>n, p<=n. Primalidade/fatoração são inteiras, pesos de logaritmos e kernels numéricos não certificados. Os modelos limite são log(4.2)=1.435084525... e log(3)=1.098612289....

| N | média semiprimos faixa 1/u | maior erro absoluto faixa 1 | média faixa 2/u | maior erro absoluto faixa 2 | max soma linha M/(N log N) | max soma coluna M/(N log N) | massa apagada primeira janela/H |
|---:|---:|---:|---:|---:|---:|---:|---:|
|64|1.03625025|0.882559011|0.940982093|0.649888669|2.90453948|1.45426881|0.870926774|
|128|1.09134468|0.7660455|0.952078345|0.520142604|2.66653962|1.46154205|0.91383373|
|256|1.22093052|0.539892832|0.975080141|0.378174524|2.76319337|1.12885573|1.06681035|
|512|1.17380706|0.538777336|1.0132497|0.335669368|2.35765505|0.987639472|0.979986415|
|1024|1.23505855|0.449786684|1.03775282|0.299775943|1.95730138|0.789653044|1.04140769|

A matriz numérica usa pesos de von Mangoldt reais APAGADOS, e mede somente a perturbação, não a norma bilinear inteira de Lambda nem uma verificação de RH. A primeira janela de cada bloco é precisamente uma das removidas. As massas normalizadas próximas de 1 mostram que uma remoção completa pode coexistir com pequenas somas de linha/coluna na escala do lema. Os valores dos semiprimos ainda são finitos, não validação da assíntota condicional. Nenhuma execução remota foi iniciada.

## 6. Decisão científica

O controle de intervalos móveis e a assíntota das faixas de semiprimos representam um ganho analítico sobre a soma separada de erros em módulo, mas não fornecem ganho pontual. A obstrução da matriz demonstra por que repetir estimativas quadráticas bilineares da mesma escala não basta. Suspender esta linha restrita como rota para eliminar a última exceção. Uma continuação deve usar estrutura adicional, por exemplo comparar a fórmula explícita com estimativas localizadas de momentos superiores, ou explorar uma identidade simultânea entre Lambda e lambda que a remoção não satisfaz. A prova formal original de RH deve continuar sendo auditada separadamente; não se presume que ela forneça a estimativa adicional.

Main e prova upstream preservadas, sem PR, merge, build remoto ou gasto externo iniciado. Formalização Lean, revisão independente e avaliação de originalidade pendentes. Legendre permanece em aberto.
