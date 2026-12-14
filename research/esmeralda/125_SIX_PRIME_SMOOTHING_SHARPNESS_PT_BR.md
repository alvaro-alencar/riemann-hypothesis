# Etapa 125 — Otimalidade quadrática e obstrução bilateral no setor de seis primos

14/12/2026. HEAD inicial confirmado fa8c74002289ddf0f77ddeab3391d45fe1fa2440 (124), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38,90,95,98,120,123,124. Diagnóstico substantivo incondicional: o erro absoluto quadrático da regularização ESPECÍFICA da 124 é de ordem ótima, inclusive restrito a seis fatores primos distintos, todos grandes e abaixo de n. Há contribuições de ambos os sinais, não apenas um viés do setor semiprimo. Isso orienta a escolha do método; não prova Legendre, não controla a soma espectral principal e não reivindica novidade científica.

## 1. Enunciado

Use H_n=2n+1, W_n(t)=30v²(1-v)², v=(t-n²)/H_n, A e A_T exatamente da 124, com L_n=log n. Ponha C6(n)={n²<t<(n+1)²: t produto de seis primos distintos, n^.09<p<=n para cada p|t}. Defina D_±(n,T)=sum_{t in C6(n)} W_n(t) [±(A_T(t)-A(t))]_+, onde [x]_+=max(x,0).

Existem constantes positivas c0,C0,T0 tais que, para N inteiro suficientemente grande e T0<=T<=sqrt(log N),

    c0 N²/T² <= sum_{N<=n<2N} D_±(n,T) <= C0 N²/T².       (1)

As duas desigualdades inferiores valem SEPARADAMENTE para + e -. Em particular para cada sinal existe uma base do bloco com D_±/H_n >= c0/(3T²); não se afirma que seja a mesma base nem que todos os n tenham tal erro. A cota superior é 124 eq.(1), aplicada com c=.09, somando H_n=3N²; seu resto é absorvido porque T<=sqrt(log N). A cota inferior será provada abaixo. Vale também com qualquer máscara (t,Q)=1 que só exclua primos <=n^.09, incluindo os primoriais Q<=n^D com D fixo para N grande (o maior primo do primorial é O_D(log n), pelo TNP). Não se afirma igualdade assintótica com constante nem extensão a T=log N.

## 2. O sinal local provém de uma partição isolada, não da positividade do kernel

Para a densidade K da 124, ponha B(s)=integral_s^infinito (y-s) K(y)dy, s>=0. K é não negativa, contínua e positiva fora de seus zeros discretos, logo min_{0<=s<=1} B(s)=B(1)>0. Também B(s)<< (1+s)^-2. Por (4) da 124,

    A_T(t)-A(t) = (L_n/T) sum_{S subset {0,...,5}} (-1)^|S| B(T|x_S|),
    x_S=(log t-2 sum_{i in S} log p_i)/L_n.               (2)

Não há sinal universal, pois os pesos alternam. Considere os vetores exatos de expoentes a (divididos por 100):

    a^(+)=(31,69,11,12,13,64)/100, S_+={0,1};
    a^(-)=(11,20,69,13,22,65)/100, S_-={0,1,2}.

Em cada vetor a soma é 2; a soma de a_i em S é 1. Os únicos subconjuntos com soma 1 são S e seu complemento, como verificado por enumeração finita dos 64 subconjuntos; as demais somas distam pelo menos .02 de 1. Todos os expoentes são distintos, entre .11 e .69. Por continuidade, numa vizinhança fixa suficientemente pequena, todas as demais |x_U| são >=.02 e todos os primos estão em C6(n), para N grande. Se adicionalmente |x_S|<=1/T, os dois termos dominantes de (2) têm sinal (-1)^|S| (pois 6 é par), e magnitude >=2 B(1). Os 62 outros, somados em módulo, são O(T^-2) com constante absoluta. Escolha T0 suficientemente grande para esse custo ser <=B(1). Segue

    (-1)^|S| (A_T-A) >= B(1) L_n/T.                       (3)

Isto não é sinal de A em si, mas do erro. A prova usa a fórmula exata de convolução, não inferência experimental nem hipótese sobre a distribuição dos divisores.

## 3. Muitos produtos reais no tubo de espessura 1/T

Congele L=log N e a escolha de T para o bloco. Fixe delta>0 suficientemente pequeno, por exemplo 10^-4, e depois aumente T0 se necessário. Para i=1,2,3,4 escolha primos independentes com b_i=log p_i/L em (a_i-delta,a_i+delta]. Para i=0 escolha b_0 no intervalo de centro 1-sum_{i in S, i!=0} b_i e raio 1/(16T). Finalmente escolha p_5 primo em (N²/m,4N²/m), m=prod_{i=0}^4 p_i. Assim b_5=2-sum_{i=0}^4 b_i+O(1/L). Todos os b_i diferem de a_i por no máximo 5delta+1/(16T)+O(1/L); aumentando T0 e N preservamos a separação dos subconjuntos e intervalos distintos para cada índice. Nenhum primo se repete; a fatoração única e as bandas disjuntas garantem que não contamos o mesmo produto várias vezes. Para o n com n²<t<(n+1)² (automaticamente N<=n<2N e t não é quadrado),

    |log t/L-2 sum_{i in S} b_i| <= 1/(8T)+log(4)/L.

Como T<=sqrt(L), L_n>=L, para N suficientemente grande |x_S|<=1/T. E para os outros subconjuntos |x_U|>=.02, pois a separação no centro é pelo menos .04 em x, enquanto as perturbações são menores que .02 com delta e T0 como acima. Portanto (3) vale em todos os produtos selecionados.

A entrada de Mertens ponderado sum_{p<=x} log p/p=log x+O(1) implica, por soma parcial,

    sum_{N^u<p<=N^v} 1/p = log(v/u)+O(1/L),

uniformemente quando .09<=u<=v<=.9. Não requer TNP uniforme em intervalos muito curtos; a largura logarítmica 1/(8T) é >>1/L. Para evitar a gralha de denominador da eq.(1.4) no original de Selberg, a forma ponderada também segue diretamente de log(floor(x)!)=sum_{p^k<=x} log p floor(x/p^k), Stirling, theta(x)<<x e convergência de sum_p log p/p². De fato as partes inteiras na contribuição k=1 custam O(theta(x))=O(x), e a contribuição k>=2 é O(x) pela série convergente. Dividir por x dá a forma indicada.

As quatro escolhas fixas têm cada uma soma recíproca >>_delta 1. A quinta (i=0) tem soma recíproca >>1/T uniformemente nas outras quatro, pelo Mertens acima. O TNP de Selberg (1949), eq.(1.1), dá >> N²/(m L) escolhas para p_5, pois N²/m cresce uniformemente como potência positiva de N, e o intervalo tem razão 4 fixa. Logo há >> N²/(T L) produtos distintos de cada tipo na casca. A cota de baixo não utiliza uma assíntota de primos em intervalo de largura sqrt(x).

## 4. Evitar perda de toda a massa nas bordas de W

Usar apenas a contagem macroscópica não basta para transferir ao kernel. Retomamos a prova da 124 eq.(2) para qualquer subintervalo J da janela, de comprimento h. Para s<=1/100 ela dá

    # {d,e: de in J, P^-(de)>n^.09, |log(e/d)|<=s log n}
       << h(s log n+1/n)/(log n)^2 + n^.81.               (4)

Justificativa da adaptação: mantenha R=n exp(-s log n/2), B=(n+1)exp(s log n/2) como inclusões externas; substitua os extremos X,Y no cálculo de pisos pelos extremos de J. Ambos continuam ~n² e sua diferença é h. O termo de densidade é h log(B/R)/(l1 l2); o erro da comparação harmônica continua O(n^.01) porque h<=H_n. O mesmo teste de segunda derivada e Erdős–Turán com K=floor(n^1/4) têm os mesmos expoentes (nenhuma dependência inversa de h). Com D=floor(n^.01), a expansão dos dois crivos custa O(D^4 n^.76 log n)=O(n^.81). Logo a prova se aplica inclusive para J fechado nas bordas, por contabilizar extremos como na 124. Não se está inferindo (4) apenas do enunciado de janela inteira.

Para os produtos acima há uma testemunha d=prod_{i in S} p_i, e=t/d, com razão logarítmica <=1/T; cada t distinto determina um par distinto. Escolha T0>=100, s=1/T. As duas faixas de borda de comprimento rho H_n (rho fixo positivo pequeno) contêm, em TODO o bloco, no máximo

    O(rho N²/(T L)+rho N/(L²)+N^1.81)

testemunhas desse tipo por (4). O último termo é o(N²/(TL)) uniformemente para T<=sqrt(L). Escolha rho>0 fixo suficientemente pequeno em relação à constante inferior da seção 3 e à constante de (4), para cada um dos dois tipos. Ao menos uma fração fixa dos produtos permanece com rho<=v<=1-rho, portanto W>=30rho²(1-rho)²>0. Multiplicando a contagem inferior pelo peso de (3), com L_n>=L, obtemos a cota inferior em (1) separadamente. A máscara de primorial não altera esses produtos para N grande. Concluímos que o erro absoluto normalizado O(T^-2) da 124 não pode ser trocado por o(T^-2) uniforme em n,T neste regime, nem há sinal universal do erro por inteiro.

## 5. Consequência e decisão

Não há contradição com a possibilidade de uma estimativa assinada melhor: as regiões de sinal oposto podem cancelar na mesma janela, e o presente resultado NÃO estabelece uma cota inferior para |sum W(A_T-A)|. Tampouco exclui regularizadores de outra família, correção dependente do tipo da partição, ou T fora da faixa declarada. Ele exclui uma melhora genérica do erro ABSOLUTO para este regularizador, mesmo eliminando todos os semiprimos, repetidos, primos pequenos e primos acima de n. Não vale a pena perseguir apenas outra potência de T na mesma majorante. A próxima direção justificável é preservar a compensação entre os setores de partições 2+4 e 3+3 nas somas de produtos de senos ou examinar uma correção assinada das incidências equilibradas. Não obtivemos controle do termo espectral principal, E_Q/H<2, nova cota para R_Q ou eliminação das exceções de Legendre.

## 6. Fontes e testes

Fonte primária TNP: A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), 305–313, eq.(1.1) p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (página visualizada nesta rodada). Fonte de discrepância: P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf (página visualizada). A estimativa de segunda derivada e construção do crivo são reutilizadas da 124, não atribuídas como novas aos autores. A dedução é incondicional quanto a RH, sujeita à revisão independente da prova e da entrada da 124.

Código six_prime_smoothing_sharpness_test.js: corpo run executado duas vezes em V8, segunda imediatamente antes de publicar a mesma representação. Geometria em inteiros com denominador 10^6, verificando todas as máscaras e a separação; os produtos reais são BigInt e a posição em janelas foi verificada por quadrados exatos, os primos por crivo até 2 milhões. Quadraturas Simpson do coeficiente regularizado e diferenças em ponto flutuante, não certificadas, com vetores sintéticos e 39 configurações de primos reais (cada qual com três bandas). A escolha experimental da última âncora aproxima a igualdade das partições, não amostra aleatoriamente a casca assintótica. Os testes não provam a contagem inferior nem as constantes efetivas. Saída efetiva:

{
  "geometry": 9216,
  "signChecks": 144,
  "physical": 117,
  "physicalMatched": 117,
  "rows": [
    {
      "S": 2,
      "T": 512,
      "minScaled": 2.553290449787923,
      "maxScaled": 2.64644843985549
    },
    {
      "S": 2,
      "T": 1024,
      "minScaled": 2.5541785566398403,
      "maxScaled": 2.6473295559019334
    },
    {
      "S": 2,
      "T": 2048,
      "minScaled": 2.5544033498632075,
      "maxScaled": 2.6475525915938647
    },
    {
      "S": 3,
      "T": 512,
      "minScaled": 2.5735427752192095,
      "maxScaled": 2.6666382186379565
    },
    {
      "S": 3,
      "T": 1024,
      "minScaled": 2.559554765408393,
      "maxScaled": 2.6526952882819614
    },
    {
      "S": 3,
      "T": 2048,
      "minScaled": 2.5557332397029313,
      "maxScaled": 2.6488815206819254
    }
  ]
}

Sem certificação Lean, revisão independente ou alegação de originalidade. Legendre permanece em aberto; nenhuma nova demonstração de RH. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
