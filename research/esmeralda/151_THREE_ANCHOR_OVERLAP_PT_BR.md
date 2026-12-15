# Etapa 151 — Cancelamento de três âncoras e desconto explícito na constante

15/12/2026. HEAD inicial 6e9816fc839b9218361a4fec9f565eca463444d8 (150); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 147–150. Mantemos a classe inteira da 150, sem limite de cardinalidade ou lacuna; em vez de tomar o módulo das duas translações correspondentes ao terceiro primo separadamente, preservamos seu cancelamento. Não se reivindica prioridade científica.

## 1. Resultado

Use exatamente J_all, H, N, W, A, z~delta log n, Z=(log n)^K (K>1 fixo), Y=exp(log n/(loglog n)^2), D=floor(Y) da 150. Então, sem hipótese RH, sujeito à validade da estimativa bilateral das etapas 147–150 (ainda sem revisão independente),

    limsup J_all/H <= C3(K)
    C3(K) = 2(log K + 1/K - 1) - Delta(K)
    Delta(K) = integral_{1/K}^1 [log(1+u)-u+u²/2] log(Ku) du/u.

Delta(K)>0 para K>1, pois a derivada de log(1+u)-u+u²/2 é u²/(1+u)>0 e o valor em zero é zero. A melhora é estrita para toda a mesma classe da 150, e não decorre de retirar uma subclasse. Para K=2, quadratura dá C3(2) aproximadamente 0.358758874 contra 0.386294361 (redução aproximada 7.13%). Os decimais são aproximações numéricas, não intervalos certificados.

## 2. Terceira âncora e integral absoluta exata

Para t livre de quadrados com lambda(t)=+1, escreva t=pqr m0 com p<q<r os três menores primos. Ponha alpha=log p, beta=log q, gamma=log r, T(x)=max(0,min(2alpha,alpha+beta-|x|)). A identidade de duas âncoras de 147, separando o estado do terceiro primo, fornece

    A(t)=sum_{UV=m0} lambda(U) F(log(U/V)),
    F(x)=T(x-gamma)-T(x+gamma).

O sinal da segunda parcela é negativo porque lambda(r)=-1. F é ímpar, não negativa em x>=0, não positiva em x<=0. Para x>=0, F cresce fracamente até gamma (T(x-gamma) cresce e T(x+gamma) decresce); depois decresce, pois 2gamma>=alpha+beta torna T(x+gamma)=0. Assim cada supernível de |F| é união de no máximo dois intervalos. A altura é <=2alpha.

A integral de T é 4alpha beta. Com h=(alpha+beta-gamma)_+, temos min(T(x-gamma),T(x+gamma))=(h-|x|)_+; isto usa gamma>=beta>=alpha, de modo que a parte sobreposta está nas rampas, não nos platôs. Sua integral é h². Logo

    (1/2) integral_R |F(x)| dx = 4alpha beta - h².          (A)

A economia desaparece quando r>=pq. Não se presume que F ou A tenha sinal universal no setor par.

## 3. Aplicação uniforme do crivo já construído

Mantenha a=1/50 e o corte d<=n^a, d produto de TODOS os primos de t até Y. A cauda d>n^a continua o(H log^(-C)n) para cada C fixo pela seção 2 da 150 (Rankin, Shiu, Cauchy–Schwarz), sem nenhuma mudança. Se q<=Z<Y e r>Y, d=pq; use a majorante de duas âncoras da 150, sem fatores adicionais.

Se r<=Y, escreva d=pqr m, e decomponha cada divisor do restante como kU, k|m, UV=t/d. Então

    A(t)=sum_{k|m} sum_{UV=t/d} lambda(k)lambda(U)
                      F(log(k² U/(m V))).

O sinal foi mantido dentro de F; tome módulo somente agora. U,V são Y-rugosos. Se x=log(k² U/(m V)), então U=sqrt(t) exp(x/2)/(sqrt(pqr) k). Um intervalo (l,u) de supernível de |F| induz a banda externa

    R=n exp(l/2)/(sqrt(pqr) k), B=N exp(u/2)/(sqrt(pqr) k).

Seu comprimento logarítmico é (u-l)/2+log(N/n). Como suporte de F está em |x|<=log(pqr), R>=n/(pqr k)>=n/d e B<=N/k<=N. Logo cada banda satisfaz exatamente as hipóteses geométricas do crivo de 149, seção 3. Há no máximo duas bandas por nível; integre o peso W e os níveis (altura <=2alpha). Por (A), para cada d,k o principal dividido por H é no máximo

    [4alpha beta-h²+4alpha log(N/n)]/(d G(D)^2),

com erro O(D^4 n^(7/8) log²(2n)/H). Contar <=n^(2a) pares d,k dá o mesmo resto o(1) de 150. O termo de fronteira 4alpha log(N/n) é <= 2 log(N/n)/log z vezes 2alpha beta; também desprezível após a soma (ver abaixo). Nenhum crivo novo ou hipótese de independência foi introduzido.

## 4. Soma principal e desconto

Fixe p<q<=Z e ponha P(v)=prod_{v<s<=Y, s primo}(1+2/s). Depois de somar k|m, relaxe d<=n^a somente no majorante não negativo (A). Para a classe r>Y, a parcela principal é 2alpha beta/(pq G(D)^2). Para z<p<q<r<=Y, é

    (4alpha beta-h²) P(r)/(pqr G(D)^2).

Ignore temporariamente os termos de fronteira. A identidade finita P(q)=1+sum_{q<r<=Y}(2/r)P(r) mostra que a soma dos termos sem h² é EXATAMENTE o principal da 150:

    2/G(D)^2 sum_{z<p<q<=Z} alpha beta P(q)/(pq).

O desconto é

    D_n = 1/G(D)^2 sum_{z<p<q<=Z, q<r<=Y} h² P(r)/(pqr).

A parcela r>Y não é subtraída. Os termos de fronteira são o(1), porque a soma dos termos sem desconto é O_K(1) pela 150 e cada termo de fronteira é O(log(N/n)/log z) vezes seu principal sem desconto. Mantemos o controle da cauda e dos erros de discrepância independentemente do desconto.

Pela estimativa uniforme de Mertens da 150, P(r)/G(D)^2=(1+o(1))/(log r)^2. O desconto só tem suporte r<pq<=Z²<Y. Para A0=log z, a medida

    nu_A = sum_{p>z} (log p)/(A0 p) delta_{log p/A0}

em qualquer intervalo compacto [1,B] tem cumulativa x-1+O(1/A0), pela soma de log p/p=log x+O(1). Portanto converge fracamente para Lebesgue, assim como seu produto triplo (por aproximação por retângulos). A fronteira dos domínios ordenados tem medida de Lebesgue zero; o integrando é limitado no compacto 1<=x,y<=K+1, 1<=w<=2(K+1). Como log Z/log z->K, segue

    D_n -> integral_{1<x<y<K} dx dy/(xy)
                integral_y^{x+y} (x+y-w)^2 dw/w³.

A integral interna é log(1+x/y)-x/y+(x/y)^2/2, por integração elementar. Substitua u=x/y, depois troque a ordem: 1/K<u<1, 1/u<y<K, integral dy/y=log(Ku). Isso dá Delta(K). Subtraindo do limsup da 150 concluímos C3(K). Em particular o desconto não exige uma hipótese probabilística de distribuição do terceiro primo na janela: resulta da soma de majorantes por classes aritméticas completas.

## 5. Evidência executada

Código three_anchor_overlap_test.js, commit 6f22a0cd37543e3cce50a5cae519dbc706e777c5, blob 14fdd24c7f6110877c5a2d3779585fafdaec393f. O corpo run foi executado duas vezes em V8, com resultados idênticos. O arquivo publicado foi recuperado e comparado integralmente. Saída:

    {"limit":240000,"geom":4280,"points":424160,"cases":19209,"terms":39102,"overlap":7279,"diagnostics":[{"K":1.5,"old":0.14426354954966225,"saving":0.011493269970176951,"new":0.1327702795794853},{"K":2,"old":0.3862943611198908,"saving":0.02753548719059442,"new":0.3587588739292964},{"K":3,"old":0.8638912440028861,"saving":0.054276999633863024,"new":0.8096142443690231},{"K":4,"old":1.2725887222397811,"saving":0.07444246577183411,"new":1.198146256467947},{"K":6,"old":1.9168522717894434,"saving":0.10346116636205958,"new":1.813391105427384}]}

A geometria usa logs inteiros sintéticos: os vértices e o zero de mudança de sinal estão na malha inteira, de modo que a regra dos trapézios integra |F| exatamente. points conta avaliações de sinal. cases compara exp(A) direto com a identidade de três âncoras usando razões BigInt exatas, sem tolerância, para os t livres de quadrados de paridade par e omega>=4 até o limite; terms conta pares U,V. overlap conta r<pq, condição geométrica de suporte, não necessariamente contribuição positiva nem ganho aritmético observado. A quadratura por ponto médio com 100000 e 200000 subintervalos concordou dentro de 1e-9; não é certificação de erro analítico. Testes não certificam Shiu, a discrepância, nem o limsup.

Fonte primária consultada: M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf, imagem conferida: enunciado de Shiu, condições (i),(ii), uniformidade em x,y,q. Para g=tau² e q=1, x=n², y=H, alpha=1/3, beta=1/3 satisfazem as hipóteses para n grande. A estimativa bilateral e Mertens são as rederivações internas de 147–150; nesta rodada não houve nova inspeção dos originais de Erdős–Turán nem de Selberg. A fórmula (A) e o desconto integral são deduções do caderno, sem reivindicação de novidade bibliográfica.

## 6. Decisão e limites

Usar a terceira âncora para conservar cancelamento dentro do mesmo majorante absoluto. O desconto cresce mais lentamente que a constante original: F0(u)=log(1+u)-u+u²/2<=u³/3, então Delta(K)<= (log K)/9, ao passo que C2(K)~2 log K. Assim esta única terceira âncora não basta para controlar q arbitrário; C3(K) ainda diverge quando K cresce. Não se melhora R_Q nem E_Q global, não se obtém E_Q/H<2. Nenhuma certificação Lean, revisão independente ou prova de Legendre/RH. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
