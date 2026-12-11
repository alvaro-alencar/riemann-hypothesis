# Etapa 66 — Marginais conjuntas de divisores curtos livres de quadrados

11/12/2026. Base b157a7a3e1c8f4c942864f7408b85cefb2c8bbd5. Lidas novamente as Etapas 62–65, 61 e 25. A revisão preliminar das Etapas 63–65 não identificou uma separação da parcela par; não é revisão independente nem certificação dessas provas. Obtemos uma família nova de informações pontuais, por um argumento Tipo II que não exige supor as assíntotas das Etapas 63–65. A informação distingue perturbações invisíveis a todas as marginais individuais. Não é prova de Legendre/RH nem reivindicação de originalidade.

## 1. Enunciado

X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Fixe k>=2 inteiro, kappa=1/20, epsilon=1/100000 e eta=epsilon/4. Permita pesos complexos arbitrários alpha_i(p) de módulo <=1, dependentes de n, definidos nos primos p>n^kappa; em particular indicadores de bandas ou subconjuntos arbitrários de primos. Seja I um intervalo real contido em [1,n]. Para 1<=Q<=n^epsilon defina

    M_{k,Q,I}(n) =
      sum_{X<t<X+H,(t,Q)=1} mu²(t) W(t)
      sum_{p_1,...,p_k distintos, p_i>n^kappa, d=p_1...p_k in I, d|t}
        prod_i alpha_i(p_i).

As tuplas são ordenadas. Para a soma sem ordem com pesos simétricos, divida por k!. Os primos da tupla não podem dividir Q. Afirmamos, uniformemente em I,Q e em todos os pesos acima,

    M_{k,Q,I}(n) =
      H delta(Q) sum_{p_i distintos, p_i>n^kappa, (d,Q)=1, d in I}
                 prod_i alpha_i(p_i)/(p_i+1)
      + O_k(n^(1-eta)),

    delta(Q)=zeta(2)^(-1) prod_{p|Q} p/(p+1).

O termo principal é a densidade correta de múltiplos livres de quadrados e coprimos com Q. É uma estimativa para a soma de uma família de divisores, não para cada divisor com erro relativo pequeno. A uniformidade é em pesos SEPARÁVEIS, não em coeficientes arbitrários sobre produtos. Em especial, a matriz de discrepâncias de incidência de pares curtos tem pequena norma de corte (somas sobre quaisquer subconjuntos cartesianos de primos, com corte adicional no produto). A economia de potência é menor que a escala de contagem H/log n. Se k>20, a soma é vazia; mantemos o enunciado para todo k fixo. A fronteira n^kappa se refere aos fatores dos DIVISORES observados, não afirma rugosidade de todos os inteiros da janela.

## 2. Expansão quadrática e densidade

A função mu²(t)=sum_{a²|t} mu(a) permite incluir temporariamente todas as tuplas, mesmo com repetições, pois se d não for livre de quadrados a soma física é exatamente zero. Restringimos a tupla a (d,Q)=1. Trunque a<=T=floor(n^epsilon). A cauda física tem suporte em inteiros divisíveis por algum a² com a>T, de cardinalidade O(H/T+n^(2/3)). De fato, até a=n^(2/3) conte múltiplos; para a maior fixe o cofator m=t/a²=O(n^(2/3)) e note que (n/sqrt m,(n+1)/sqrt m) tem comprimento <=1. Por inteiro t o número de tuplas admissíveis é O_k((log n)^k), ou mesmo O_k(1) pois os fatores excedem n^kappa. A soma absoluta em a é <=tau(t)<<n^(epsilon/4). Usamos aqui a cota elementar tau(t)<<_s t^s para todo s>0 (produto sobre potências de primos, absorvendo os finitos primos pequenos). O erro é O_k(n^(1-eta)).

Como a<=T<n^kappa, necessariamente (a,d)=1. Mantendo (a,Q)=1, expanda coprimalidade por e|rad(Q) com peso mu(e). Portanto a soma truncada é

    sum_{a<=T,(a,Q)=1} mu(a) sum_{e|rad Q} mu(e)
       sum_{p_1,...,p_k, (d,Q)=1, d in I}
          prod alpha_i(p_i) sum_{j} W(a² e d j).

Esta igualdade NÃO exige que os primos p_i sejam distintos; a condição (a,d)=1 é garantida pelo tamanho dos fatores, não por uma hipótese probabilística.

Ponha b=a²e. Poisson em j fornece para cada d

    H/(bd) sum_{h in Z} what(h H/(bd)) exp(-2pi i h X/(bd)),

onde what é a transformada de Fourier de w. O modo zero, ao restaurar a>T, custa O_k(H log^k(n)/T), pela convergência de sum a^-2 e pelo majorante sum_{tuplas}1/d<= (1+log n)^k (pode-se usar Mertens para eliminar os logs, mas não é necessário). O fator rho(Q) sum_{(a,Q)=1}mu(a)/a² é delta(Q), por Euler. Assim o modo zero restaurado é H delta(Q) sum_{tuplas}prod alpha_i/d.

A remoção das tuplas repetidas custa O_k(H n^-kappa (1+log n)^k), pois a repetição impõe um fator p^-2 e sum_{m>n^kappa}m^-2<<n^-kappa. Para tuplas distintas, substituir 1/d por prod_i 1/(p_i+1) custa igualmente O_k(H n^-kappa (1+log n)^k), pela desigualdade 1-prod_i(1+1/p_i)^-1 <= sum_i 1/p_i. Essa substituição recupera a densidade exata: para um primo marcado p∤Q o fator local de livre de quadrados muda de 1-p^-2 para p^-1-p^-2; sua razão é 1/(p+1). Se p²|d a densidade é zero. Para p|Q o fator local é 1-p^-1. A correção de densidade foi estimada, não pressuposta nula.

## 3. Lema Tipo II para pesos separáveis

Para D>=n^(1-10epsilon), D<=n, J subintervalo de [D,2D] interseção [1,n], e n^(-3epsilon)<=|beta|<=n^(12epsilon), considere a soma de prod alpha_i(p_i) exp(2pi i beta n²/d) sobre TODAS as tuplas (incluindo repetidas) com d in J, (d,Q)=1, p_i>n^kappa. Agrupe p_1 de um lado e v=p_2...p_k do outro. O coeficiente de v tem módulo <=(k-1)! por unicidade de fatoração com multiplicidade; cada coeficiente de p_1 tem módulo <=1. Ambos os lados são >=n^kappa. A coprimalidade é independente em cada lado. Não imponha ordenação ou exclusão de repetições antes de Cauchy-Schwarz: um corte aritmético cruzado desse tipo impediria o argumento simples de intervalos abaixo.

Particione os lados em caixas diádicas, permutando-os quando necessário para P<=R. Nas caixas não vazias, PR comparável a D, P>>n^kappa, R>>n^(1/2-5epsilon). Particione o lado curto em blocos de comprimento L=floor(n^(kappa/2)). Aplique Cauchy-Schwarz no lado longo. A diagonal no segundo momento custa O_k(LR). Para p!=q no mesmo bloco, Delta=|p-q|<=L, a fase em r do lado longo é

    g(r)=beta n²(1/p-1/q)/r,
    |g''(r)| comparável a F Delta/R,
    F=|beta|n²/D² in [n^(-3epsilon),n^(32epsilon)].

O corte de produto em J para os dois índices é interseção de intervalos em r. Os coeficientes do lado longo já foram removidos por Cauchy-Schwarz. O teste da segunda derivada fornece

    |sum_r exp(2pi i g(r))|
       << R [sqrt(F L/R)+1/sqrt(F R)].

A referência conferida visualmente nesta rodada é Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . Como as derivadas têm comparação por constantes absolutas na caixa, a hipótese do teste é satisfeita. O uso da estrutura Tipo I/II é contextualizado pelo artigo original Green–Tao, Quadratic uniformity of the Möbius function, Lema 4.1, p.1876, https://aif.centre-mersenne.org/item/10.5802/aif.2401.pdf (trecho textual recuperado); aqui NÃO invocamos uma identidade de Vaughan para os pesos arbitrários, porque a fatoração separável já é dada.

O módulo de cada bloco é

    <<_k LR [1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2).

As duas parcelas não diagonais têm expoentes no máximo -1/4+kappa/4+37epsilon/2 e -1/4+4epsilon, respectivamente, ambos inferiores a -kappa/2. Logo a caixa custa O_k(PR n^(-kappa/4)), somando O(P/L) blocos. O último bloco incompleto obedece à mesma estimativa majorada. O total sobre O(log² n) caixas é O_k(n^(1-kappa/5)). O lema vale para pesos complexos arbitrários separáveis, cortes em subintervalos e beta de ambos os sinais.

## 4. Fechamento do orçamento de Poisson

Temos b<=n^(3epsilon) e no máximo n^(2epsilon) escolhas a,e. Por duas integrações por partes, w=w'=0 nas fronteiras, a soma absoluta dos modos não nulos para cada d é O(bd/H); restringindo a |h|>K recebe fator O(1/K). A multiplicidade de tuplas ordenadas para cada d é <=k!.

Para d<=n^(1-10epsilon), o custo somado sobre a,e é O_k(n^(1-15epsilon)), pois sum_{d<=D}d<=O(D²). Para |h|>n^(12epsilon), o custo é O_k(n^(1-7epsilon)). Para os modos restantes beta=-h/b está na faixa do lema. A amplitude H/(bd) what(hH/(bd)) tem supremo e variação total em cada bloco diádico O(n^(32epsilon)): o prefator é O(n^(10epsilon)), o argumento de Fourier O(n^(22epsilon)), as derivadas da transformada são limitadas pela integral de |w| e v|w|; derivar em d introduz fator 1/d. A somação parcial aplica o lema em subintervalos arbitrários do bloco. Somar escolhas a,e,h e os O(log n) blocos dá

    O_k(n^(1-kappa/5+46epsilon) log n)=O_k(n^(1-eta)).

O orçamento é folgado também para a cauda física, o modo zero e a correção da densidade. Nenhuma entrada RH, nenhuma distribuição dos primos da própria janela e nenhuma das assíntotas das Etapas 63–65 é pressuposta. O corte I pode ser móvel, bem como os pesos separáveis.

## 5. Informação genuinamente adicional e obstrução remanescente

O ganho sobre a Etapa 62 é a incidência conjunta de fatores curtos, não apenas o total de divisores primos individualmente. Por exemplo, para k=2 e dois subconjuntos disjuntos P1,P2 de primos >n^kappa, a estimativa controla a massa ponderada de pares p in P1, q in P2 com pq<=n, contando divisibilidades múltiplas e não necessariamente inteiros distintos. Ela é válida para a população livre de quadrados, com Q crescente. Para bandas multiplicativas de largura fixa em torno de n^u e n^(1-u), com kappa<u<1-kappa, ambas abaixo dessas potências e com produto <=n, o termo principal é O(H/log² n) pelo TNP e soma parcial; assim a massa absoluta do coeficiente A em um setor fixo de paridade par de inteiros com um par nessas bandas é O_r(H/log n), usando |A(t)|<=2^r log t. A multiplicidade de incidência só aumenta a majorante. Não se deduz uma cota global pela união de um número crescente de bandas sem pagar o custo dessa união.

A informação é independente das marginais individuais no sentido seguinte, que verificamos num exemplo físico. Tome quatro triplos neutros distintos t_ij=p_i q_j r_ij na mesma janela, com p_i,q_j primos distintos entre si e r_ij>p_i q_j. Então A(t_ij)=A0(t_ij)=0, mu²=1, não há quadrados próprios, e os únicos primos curtos de t_ij são p_i,q_j. Altere a massa ponderada W(t_ij) em +a,-a,-a,+a (ordem lexicográfica), onde 0<a<=min W(t_ij). Isso corresponde a pesos artificiais em [0,2], conserva massa, todos os momentos centrados e TODAS as marginais de primos curtos para Q=1, mas altera a marginal conjunta do par p_1,q_1 em a. Se todos os fatores forem >n^kappa, também é invisível aos filtros Q<=n^epsilon. Não se afirma existência de tais retângulos em toda janela ou assintoticamente; o exemplo abaixo é finito. Esse contramodelo não elimina os primos, apenas demonstra independência linear das novas observações.

Exemplo executado: n=128, triplos 16570=2*5*1657, 16394=2*7*1171, 16395=3*5*1093, 16527=3*7*787. O numerador comum da alteração, com denominador H^4, é 183027000; todas as massas individuais foram verificadas em BigInt. A alternância preserva ainda a marginal longa de contagem no suporte, mas não se afirma preservar marginais longas logarítmicas sem correção adicional.

Não se obteve uma desigualdade estrita para E_Q^sf/H. Os divisores curtos observados têm produto <=n, não fornecem automaticamente a incidência de pares de primos cujo produto é >n (caso essencial nos triplos equilibrados). Tampouco controlam distribuições conjuntas arbitrárias entre os divisores curtos e os cofatores longos. A próxima investigação deve buscar uma desigualdade dual que realmente utilize a nova informação, ou demonstrar uma obstrução que a preserve. Evitar confundir uma nova família de estimativas Tipo II em escala de divisores com uma prova de distribuição dos próprios primos na janela. As Etapas 63–65 continuam sujeitas a revisão independente.

## 6. Testes executados

joint_short_divisor_marginal_test.js, corpo da função run executado em V8 antes da publicação da sua representação textual. Não se alega execução separada de Node. 246 verificações exatas da expansão física completa com mmc, 131 da expansão truncada independente, 84 verificações explícitas de repetições, 24 da decomposição separável com coeficientes assinados, 57 das densidades de Euler finitas, 9 do orçamento de expoentes, 11 da perturbação em retângulo. Os pesos W na expansão física e no retângulo são inteiros BigInt com denominador comum H^4; a densidade de Euler finita também é conferida exatamente. A tabela usa ponto flutuante para o termo principal e o peso normalizado; não se trata de certificação assintótica. Os cortes finitos z=3, Q=1,30 são apenas diagnósticos e não necessariamente pertencem à faixa assintótica n^kappa e Q<=n^epsilon.

|n|Q|k|z|tuplas ordenadas|M/H|termo principal/H|erro com sinal em escala H/log n|
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|1|2|3|18|0.171237487|0.118489495|0.255934852|
|128|1|3|3|0|0.000000000|0.000000000|0.000000000|
|128|30|2|3|6|0.024897582|0.013318509|0.056182014|
|128|30|3|3|0|0.000000000|0.000000000|0.000000000|
|512|1|2|3|118|0.268902545|0.300664269|-0.198139947|
|512|1|3|3|12|0.014827550|0.011760495|0.019133286|
|512|30|2|3|72|0.046499931|0.063285122|-0.104711468|
|512|30|3|3|0|0.000000000|0.000000000|0.000000000|
|2048|1|2|3|566|0.517688146|0.517703092|-0.000113955|
|2048|1|3|3|192|0.093784981|0.076102935|0.134818862|
|2048|30|2|3|412|0.126587440|0.132640527|-0.046152487|
|2048|30|3|3|36|0.002241557|0.004893924|-0.020223284|
|8192|1|2|3|2406|0.746326886|0.746993558|-0.006007326|
|8192|1|3|3|1548|0.216425347|0.214190334|0.020139509|
|8192|30|2|3|1894|0.209245834|0.210927959|-0.015157483|
|8192|30|3|3|618|0.027630874|0.029444595|-0.016343283|
|32768|1|2|3|9688|0.979554843|0.978828459|0.007552364|
|32768|1|3|3|9138|0.416348025|0.419906258|-0.036995693|
|32768|30|2|3|8000|0.292623590|0.293353282|-0.007586760|
|32768|30|3|3|4674|0.075613699|0.076072259|-0.004767745|

Sem alegação de novidade científica, revisão independente, limiar efetivo ou certificação Lean. Nenhum merge, PR, build remoto oneroso ou gasto externo solicitado. Legendre e RH em aberto.
