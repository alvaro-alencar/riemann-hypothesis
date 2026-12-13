# Etapa 103 — Modo zero uniforme em blocos subpolinomiais por suavização e transposição

13/12/2026. HEAD inicial confirmado a1fa7a42e7f942142618e663dc601244ea4d3148 (102); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 96, 97, 99, 101, 102 e 82–83. Decisão: abandonar a transferência do conjunto excepcional do teorema de intervalos curtos para os inícios j. Em vez disso, suavizar o fator interno e transpor a soma; a média do teorema passa a ser usada no índice multiplicativo, não no índice de janelas. Dedução incondicional quanto a RH, reutiliza as estimativas anteriores de prefixos e defeitos quadráticos; não constitui revisão independente delas.

## 1. Enunciado

L=log log N, P0=log²(2N). Fixe constantes 0<a<c<min(b,1/100), b<1. Z_a=exp((log N)^a). Para primos P0<p<q<=Z_a, d=pq, mantenha as testemunhas ordenadas U,V, P^-(UV)>q, t=dUV livre de quadrados, tau(x)=max(0,min(2log p,log d-|x|)). C_0 e S_0 são os contrastes da etapa 102, com multiplicadores lambda(U)lambda(V) e lambda(V); peso 1, NÃO o kernel físico.

Para TODO bloco I=[j,j+M) de bases inteiras dentro de [N,2N), com exp((log N)^b)<=M<=sqrt N, H_I=(j+M)^2-j², provamos

    sup_j |sum_{n in I} F(n;N)|/H_I = o(1),  F=C_0 ou S_0.        (1)

Mais precisamente, a versão relaxada sem liberdade de quadrados é O((log N)^(a-c)), uniformemente em M,j. A restauração custa o(1). Exemplo: a=1/200, c=3/400, b=1/100, ganho O(log^(-1/400) N) na versão relaxada. Comparação: 102 tinha a=1/1000, b=1/10, e apenas média sobre j. Aqui o corte em âncoras pode crescer com qualquer a<1/100, a escala subpolinomial pode ser menor, e não há exceções de j para o modo zero. Não se melhora a etapa 101 para o kernel completo.

## 2. Smoothing de uma banda e transposição: o passo novo

Trabalhe no modelo relaxado e fixe p,q, e uma camada 0<=s<2log p. Ponha A=j², B=(j+M)², D=d, e K=ceil((log N)^c), h=floor(M/(d K)). No suporte da camada, U,V pertencem a [N/d,2N] (extremos inteiros inofensivos), pois sqrt(t)/d<U,V<sqrt(t). Para U fixo, as condições A<dUV<B e exp(s)/d<U/V<d exp(-s) definem uma única banda inteira J(U) para V. Quadrados internos não entram, pois p,q são os dois menores primos e cada um ocorre uma única vez; portanto usar a casca aberta equivale a somar janelas abertas. Seja f_q(v)=lambda(v)1_{P^-(v)>q}, e alpha(U)=f_q(U) no contraste C ou 1_{P^-(U)>q} no S. Ambos têm módulo <=1 e se anulam em U não rugoso.

Defina g_h(v)=h^(-1) sum_{k=1}^h f_q(v+k). Para qualquer intervalo inteiro J (inclusive vazio), a diferença entre a soma de f_q em J e a soma transladada por k é <=2k. Logo

    |sum_{v in J} f_q(v)-sum_{v in J}g_h(v)|<=h+1.             (2)

Aplicando para cada U, o erro em toda a camada é O(Nh)=O(NM/(dK)), já que h>=1 eventualmente e h<=M/(dK). Não se exige nenhuma regularidade do sinal. A soma suavizada transposta satisfaz

    |sum_U alpha(U) sum_{v in J(U)}g_h(v)|
       <= sum_{N/d<=v<=2N} |g_h(v)| # {U rugoso: A<dUv<B}.  (3)

É fundamental que o conjunto de janelas não seja promediado: (2) e (3) valem para cada bloco separadamente. Retirar a camada da contagem de U em (3) é legítimo por positividade do majorante; não se retira a rugosidade.

## 3. Contagem de U na casca transposta

Para v no intervalo indicado, a banda do produto para U tem comprimento Y_v=H_I/(dv), com Y_v>=M/d e Y_v<=4M+O(M²/N). A contagem de inteiros q-rugosos em qualquer intervalo de comprimento Y_v é O(Y_v/log q), uniformemente nos parâmetros. Prova: use o polinômio superior de Bonferroni de ordem par k=2 ceil(50 L), para excluir os primos <=q. Cada termo da contagem de múltiplos é Y_v/e+O(1), onde e é quadrado livre com <=k fatores. Cada e<=q^k, de modo que há <=q^k termos distintos. O polinômio de densidade excede o produto de Mertens prod_{r<=q}(1-1/r) por no máximo (sum_{r<=q}1/r)^k/k! = O(log^(-100) N), usando sum<=L+O(1). O produto é O(1/log q). O erro absoluto O(q^k) é absorvido por Y_v/log q, pois log(q^k)=O(L(log N)^a) e log(M/d)>=(log N)^b-2(log N)^a, com b>a. A prova é uniforme em todos os extremos, sem distribuição de primos em intervalos curtos. Assim (3) é

    << (H_I/(d log q)) sum_{N/d<=v<=2N} |g_h(v)|/v.           (4)

## 4. Média de módulos no índice v

Entrada: Matomäki e Radziwiłł, Multiplicative functions in short intervals, Annals of Mathematics 183 (2016), 1015–1056, DOI 10.4007/annals.2016.183.3.6, https://annals.math.princeton.edu/wp-content/uploads/annals-v183-n3-p06-p.pdf , Theorem 1 pp.1015–1016, conferidas visualmente nesta rodada. Para f multiplicativa real 1-limitada, o desvio da média curta de comprimento h em relação à média longa em [X,2X] é <=delta+C' log log h/log h, exceto em O(X[(log h)^(1/3)/(delta² h^(delta/25)) + delta^(-2)(log X)^(-1/50)]) inícios inteiros. Uniforme em f, delta, h. A diferença de extremos na definição de g_h é O(1/h).

Aplicamos a f_q diretamente (multiplicativa). Como na etapa 102, a estimativa de prefixos da etapa 100, eq. (3), implica média longa O_A(log^(-A) N) uniformemente para X comparável à faixa [N/(2d),4N]; não se usa RH. Essa entrada não foi reprovada independentemente nesta rodada. Os blocos diádicos que cobrem [N/d,2N] têm X=N^(1-o(1)), h<=X, log h>=(log N)^b/2, e h>=2 para N grande. Ponha delta0=(log N)^(-c). Para delta0<=delta<=2, o termo (log h)^(1/3) h^(-delta/25) é menor que qualquer potência inversa fixa de log N, pois b>c; log log h/log h=o(delta0). A desigualdade de distribuição do teorema, integrada sobre delta em [delta0,2], e a contribuição <=O(delta0) abaixo desse limiar, dão

    (1/X) sum_{X<=v<=2X}|g_h(v)|
       << delta0 + (log N)^(-1/50)/delta0
       << (log N)^(-c).                                      (5)

Usamos c<1/100. O limite superior 2 é suficiente pois |g_h|<=1. Diferentemente da escolha de um único limiar com penalidade pelo conjunto excepcional, integramos a distribuição, preservando o ganho quase log^(-1/100). Somando por faixas diádicas (5),

    sum_{N/d<=v<=2N}|g_h(v)|/v << (1+log d) (log N)^(-c).

Como (1+log d)/log q=O(1), (4) é O(H_I/d * log^(-c) N). O erro de (2) tem a mesma ordem. A integração das camadas em s custa 2log p. Finalmente, pelo TNP/soma parcial,

    sum_{P0<p<q<=Z_a} log p/(pq)
       << sum_{q<=Z_a} log q/q << log Z_a=(log N)^a.

A versão relaxada de (1) segue por soma triangular sobre âncoras, sem exceção em j e sem união sobre U ou q. A estimativa inferior de massa triangular da etapa 97 continua válida com Z_a, como em 102: B_0/H ~ 2 exp(-2gamma) a log log N, uniformemente por janela. Logo a subfamília ainda é divergente. Os defeitos de liberdade de quadrados são dominados pela massa positiva da seção 4 de 97, que é o(H_n) uniformemente para esses cortes (menores que o Z original), conforme 99/102; somá-los custa o(H_I). Isso conclui (1). A cota do defeito não é o termo R_Q de quadrados próprios.

## 5. Obstrução ao kernel físico e alcance

O passo (2) usa peso constante dentro de cada intervalo de V. Se incluirmos a fase e(h0 sqrt(dUV)), transladar V de uma unidade altera sqrt(dUV) numa escala dU/(2sqrt(t)), que não tende uniformemente a zero; pode ser de ordem 1 ou maior. Não podemos substituir a fase por uma constante na suavização nem majorar seu erro por somente duas bordas. A fonte de 2023 (Matomäki et al., Higher uniformity of bounded multiplicative functions in short intervals on average, Annals 197, 739–857, https://annals.math.princeton.edu/2023/197-2/p03 , preprint https://arxiv.org/abs/2007.15644) fornece uniformidade polinomial em escala subpolinomial exp(log^(5/8+eps) X), mas a afirmação qualitativa o(1) por si só não absorve os custos de âncoras e rugosidade. Não a usamos para (1). A decisão é preservar a média em v e buscar uma versão modulada com custo relativo, não alegar que (1) implica a cota de E_Q. Não se obteve controle de M=1, dos modos não nulos nessa escala, da faixa inteira Z, nem melhoria de R_Q, semiprimos, revisão independente, originalidade estabelecida ou certificação Lean. Legendre e RH permanecem em aberto.

## 6. Testes efetivamente executados

Executado o corpo de run de pointwise_zero_mode_smoothing_test.js em V8 antes de criar a árvore Git. Saída:
{"rows":3240,"bands":1828195,"checks":1834675,"transpose":9833616,"bonf":11050,"empty":2057501,"actual":2160,"synthetic":1080}

Os testes usam bandas inteiras abertas, camadas s=log(ell) verificadas por produtos/pisos inteiros, f_q de Liouville real e vetores sintéticos, com contraste C e S. Conferem o erro da suavização multiplicado por h, transposição exata, majorante pelo número de inteiros na banda (sem crivo) e polinômios de Bonferroni em intervalos pequenos. Os inteiros envolvidos estão abaixo de 2^53; não simulam os parâmetros assintóticos P0,Z_a, nem provam a densidade de rugosos ou o teorema de Matomäki–Radziwiłł. Sem execução separada em Node, Lean, build remoto solicitado, merge, force, PR upstream ou despesa externa.
