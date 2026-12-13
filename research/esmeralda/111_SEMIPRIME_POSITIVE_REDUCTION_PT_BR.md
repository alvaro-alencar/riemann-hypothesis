# Etapa 111 — Redução positiva pontual de TODOS os núcleos semiprimos

13/12/2026. HEAD inicial abb89998e86eba28aebc864eece744efa10a0b13 (110), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 82–83, 108–110; consultadas 84 e 96. O contraexemplo 315 da etapa 110 impede positividade termo a termo. Aqui provamos que a massa NEGATIVA inteira deste setor é menor que qualquer potência logarítmica de H, e substituímos o coeficiente assinado por um peso positivo explícito com erro uniforme O(H/log² n). Não se usa RH nem os lemas assinados 105–108; a entrada de distribuição é a etapa 110, seções 3–4, reconferida abaixo.

## 1. Enunciado e alcance

X=n², H=2n+1, B=(n+1)², W(t)=30v²(1-v)², v=(t-X)/H em (0,1), zero fora. A(t)=sum_{d|t,d<=n} lambda(d) log(t/d²). Seja S o conjunto de inteiros t=a²pq na janela aberta, p<q primos distintos; a pode compartilhar fatores com p,q. Esta decomposição é única, e todos estes inteiros têm lambda(t)=+1. Defina P(t)=2(v_p(a)+1)log p. Para Q inteiro positivo arbitrário, escreva S_Q^2={t em S:(t,Q)=1}; o sobrescrito 2 indica número de fatores do núcleo, não potência.

Para qualquer L>0 fixo, uniformemente em Q, inclusive módulo móvel,

    (1/H) sum_{S_Q^2} W(t)|A(t)-P(t)|
       << 1/(log n)^2 sum_{a>=2,(a,Q)=1} d(a²) log a(1+log a)/a²
          + O_L((log n)^(-L)).                                     (1)

Aqui d é o número de divisores. A série é absolutamente convergente. Além disso,

    (1/H) sum_{S_Q^2} W(t) max(0,-A(t)) <<_L (log n)^(-L).           (2)

E para a região de maior primo curto,

    (1/H) sum_{S_Q^2,q<=n} W(t)(|A(t)|+P(t))
       << 1/log n sum_{a>=2,(a,Q)=1} d(a²)(1+log a)/a²
          + O_L((log n)^(-L)).                                     (3)

Portanto o setor semiprimo assinado inteiro é a soma positiva explícita de P(t), mais O(H/log² n); sua soma absoluta tem a mesma aproximação, pela desigualdade ||A|-P|<=|A-P|. Se for conveniente restringir a q>n, o custo é O(H/log n), e aí a identidade A=P é exata. Estas conclusões valem para qualquer subconjunto de S também nas cotas de erro. NÃO se demonstra uma cota superior decisiva para a nova soma positiva. Em particular, procurar cancelamento interno de sinais do setor semiprimo não pode reduzir sua contribuição em uma constante vezes H.

Para Q que contenha todos os primos <=z, z>=2, cada a>=2 coprimo a Q é >z. Para qualquer 0<rho<1, as duas séries principais em (1),(3) são O_rho(z^(-1+rho)), pela cota elementar d(a²)<<_rho a^(rho/2) e absorção dos logs em a^(rho/2). Para o primorial ótimo Q_*(n) da etapa 82, z~delta log n (delta fixo positivo), (1) melhora para O_{rho,delta}(H/log^(3-rho) n) e (3) para O_{rho,delta}(H/log^(2-rho) n), nas somas antes de dividir por H. Ambas são menores que a escala H/(log n log log n) de R_{Q_*}. Não se melhora aqui a cota de R_Q propriamente dita.

## 2. Identidade exata e controle do erro por inteiro

Se q>n, então q>=n+1 e m=t/q<=n; q não divide m. Os divisores curtos de t são exatamente os divisores de m=a²p. Pela multiplicatividade completa de lambda, sum_{d|m}lambda(d)=0. Logo A=-2 sum_{d|m}lambda(d) log d. Nos fatores primos de m, todos os expoentes são pares exceto 2v_p(a)+1; o único termo não nulo na expansão de log d vem de p. Como sum_{j=0}^{2e+1} (-1)^j j=-(e+1), obtemos A=P, sem exigir gcd(a,p)=1. Em particular a²p<=n implica q>n e A=P.

Para o caso geral, lambda(t)=+1 permite A=(1/2)sum_{d|t}lambda(d)|log(t/d²)|. Particione os divisores em quartetos U,pU,qU,pqU, com expoentes de U em p,q pares. Se UV=t/(pq), o peso por quarteto é lambda(U) tau(log(U/V)), onde

    tau(x)=max(0,min(2log p,log(pq)-|x|)).

Isto segue expandindo a diferença alternada dos quatro módulos; não pressupõe a coprimalidade de a com pq. O número de quartetos é (e_p+1)(e_q+1) prod_{r!=p,q}(2e_r+1) <= d(a²). Daí, globalmente,

    |A(t)| <= 2d(a²)log p,    0<P(t)<=2d(a²)log p.                  (4)

Se p,q>a, então gcd(a,pq)=1; os quartetos correspondem a todos U|a². Como sum_{U|a²}lambda(U)=1, tau(0)=2log p e tau é 1-Lipschitz, segue

    |A(t)-P(t)| <= 2d(a²)log a,     P(t)=2log p.                    (5)

Se q>=pa², a banda de todos U|a² está no platô e a igualdade é exata. Não se afirma que todos os coeficientes sejam positivos (315 permanece contraexemplo). A cota (5) implica A>=0 quando p>=a^{d(a²)}. A restrição p,q>a é essencial ao uso de (5).

## 3. Cauda de a com peso de divisor e prova de (2)

Para T>=1, T<=n^(2/3), descarte a>T. Até a<=n^(2/3) conte múltiplos de a² na janela por H/a²+1; acima fixe m=pq<=O(n^(2/3)) e conte a no intervalo (n/sqrt m,(n+1)/sqrt m) de comprimento <=1. Para cada a, cada múltiplo admitido tem no máximo um par p<q. Pela cota elementar d(a²)<<a^(1/8) e a<=n+1, (4) e a altura 15/8 de W dão

    sum_{a>T} W(t)(|A(t)|+P(t))
      << log n [ H T^(-7/8)+ n^(3/4)+n^(19/24) ].                  (6)

A primeira parcela é a cauda de sum a^(-15/8); a segunda soma a^(1/8) até n^(2/3); a terceira é o número de m vezes n^(1/8). Nenhuma distribuição de primos ou sinal é usada. A cota de divisor com expoente arbitrário decorre do produto prod_{r^e||a}(2e+1): para r grande, 2e+1<=3^e<=r^{rho e}, e para os finitos r menores a razão tem máximo finito em e.

Fixe L>0, escolha K com 7K/8>L+1 e T=(log n)^K. Para a<=T e q<=n, p>n/a²>=n/log^(2K) n>a, e q>p>a. Escolhendo a cota de divisor com expoente 1/(2K), temos d(a²)log a <<_K sqrt(log n) log log n=o(log n). Logo (5) garante A>0 para n suficientemente grande, uniformemente em a<=T. Para q>n já há positividade exata. Assim todo peso negativo está na cauda (6), que é O_L(H/log^L n). Prova de (2) independente da entrada de discrepância.

## 4. Crivo recíproco por camada a, revisão da entrada 110

Escolha eps=1/1000, sigma=1/60, D=floor(n^sigma), K=floor(n^(1/26)). Para a<=n^eps, considere a faixa I_a=(n/a²,n] de primeiros primos. A faixa contém todos os p físicos em que q<=n, e todos em que não se pode invocar a identidade pela condição a²p<=n. Para q<=n, a=1 é impossível, porque pq<=n²; para a=1 a faixa I_a é vazia. Para a<=n^eps na faixa, p>n^(1-2eps)>a,D, q>p.

Para l<=D², Y=X ou B, e 1<=k<=K, a fase é e(x/p) com x=kY/(a²l). Temos n^(2-2eps-2sigma)<=x<<n^(2+1/26). Em cada bloco diádico y<p<=y'<=2y, y<=n, vale y<=x^(3/5)/5 para n grande. Teorema 9 de Granville–Ramaré com índice 2:

    |sum_{y<m<=y'} Lambda(m)e(x/m)|
         <= (50/3)y (x/y^(5/2))^(1/12)(log(16y))^(11/4).

O expoente de y é 19/24, positivo; o de n no majorante é 19/24+(2+1/26)/12=25/26. Retirar potências próprias custa O(sqrt(n)log² n) por bloco e há O(log n) blocos. A discrepância de Erdős–Turán com pesos positivos log p (replicação para pesos racionais, limite para reais) e integração da parte fracionária dão

    sum_{p em I_a} log p [floor(B/(a²pl))-floor(X/(a²pl))]
        = H/(a² l) sum_{p em I_a} log p/p + O(n^(25/26+o(1))).      (7)

O termo de massa/K é O(n log n/K), e a soma sobre frequências custa apenas fator logarítmico. Incluímos B no majorante de contagem; a janela física é aberta. A cota é uniforme em a,l. Não se exige distribuição em intervalos curtos de primos.

Use o crivo superior quadrático de Selberg de 110, seção 4: xi_1=1, suporte quadrado-livre i<=D, |xi_i|<=1, sum_{i,j}xi_i xi_j/[i,j]=1/G(D), G(D)=sum_{r<=D}mu²(r)/phi(r)=log D+O(1). A diagonalização usa gcd(i,j)=sum_{r|i,j}phi(r) e y_r=sum_{r|i}xi_i/i, escolhendo y_r=mu(r)/(phi(r)G(D)); o limite dos pesos segue incluindo no denominador os produtos kf, f|i e gcd(k,i)=1, como na 110. A assíntota de G segue da convolução com 1/r de uma função cujos fatores locais em s=0 valem 1 e cuja série de módulos ponderada por 1+log r converge; a fórmula local consta da 110. Expandir (sum_{i|q}xi_i)^2 em (7) majora os primos q>D, retirando q>p só no majorante positivo. Assim, para cada a,

    sum_{p em I_a, q primo>D, X<a²pq<=B} log p
       <= H/(a² G(D)) sum_{p em I_a} log p/p
                  + O(n^(25/26+2sigma+o(1))).                     (8)

Por Mertens, sum_{p em I_a}log p/p <=2log a+O(1). Para evitar a gralha de denominador na eq.(1.4) da edição digitalizada de Selberg, pode-se deduzir a forma necessária diretamente de log(floor(x)!)=sum_{p^k<=x}log p floor(x/p^k): substituir pisos por x/p^k custa O(x) pela cota Chebyshev para psi; Stirling e a convergência da série para k>=2 dão sum log p/p=log x+O(1). A cota Chebyshev segue, por exemplo, do TNP de Selberg, eq.(1.1). Logo (8) é

    << H(1+log a)/(a² log n) + O(n^(25/26+2sigma+o(1))).           (9)

Este é o ganho de somar a dependência da largura da faixa em log a, em vez de usar uma única largura polilogarítmica para todos a. Todas as somas de primos aqui são majorantes, não assíntotas dos pares.

## 5. Prova de (1) e (3)

Use (6) com T=n^eps: a cauda é O_L(H/log^L n) para todo L fixo. Para a<=T e p fora de I_a, A=P exatamente. Na faixa, p,q>a e log p>=(1-2eps)log n. Por (5), cada diferença é <=2d(a²)log a. Divida o lado de (9) por (1-2eps)log n para contar pares; multiplique por 2d(a²)log a e pela altura de W. Mantenha (a,Q)=1 e retire as demais condições coprimas somente no majorante. Somando, o termo principal é o de (1). O resto agregado, mesmo majorando todos os pesos de divisor e logs por n^o(1), é O(n^(25/26+2sigma+eps+o(1)))=o(H/log^L n), pois 25/26+2/60+1/1000<1. Não há uso de uniformidade em L que cresça com n.

Para q<=n todos os p pertencem a I_a, a>=2. Use (4), (9) e a altura de W, desta vez sem dividir por log p: |A|+P<=4d(a²)log p. A mesma soma dos restos fecha (3), com o termo principal indicado. A série converge pela cota elementar de divisor; restringir a coprimo a Q não piora a uniformidade. O fator adicional de economia 1/log n em (1) vem de a discrepância do coeficiente custar log a, não log p.

## 6. Fontes, execução e limites

Fontes primárias conferidas visualmente nesta rodada: A. Granville e O. Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf ; P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305 eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A forma quadrática de crivo e suas hipóteses são as da etapa 110. Não atribuímos as deduções novas específicas aos autores citados.

Código semiprime_positive_reduction_test.js, corpo run executado efetivamente em V8 antes do commit 34552de43bc925f7d2762058dca1e2d7a7681b42, blob recuperado 920bb406a52dd91044a3615ee2f067b248c66f6c. Saída:

    {"cases":17568,"long":10179,"boundary":17926,"overlap":2824,"negative":5383,"positiveCriterion":8130,"physical":10537,"physicalNegative":312,"tailChecks":1161}

Os 17568 casos são triplas a<=32, p<=61, q<=173, p<q; os 10537 adicionais são núcleos semiprimos nas 61 janelas n=40,46,...,400. Os demais contadores combinam as duas famílias, exceto physicalNegative e tailChecks. Usam exp(A) como razão BigInt exata, testam (4), (5), identidade com q longo (inclusive sobreposição de fatores), platô, critério de positividade e a cobertura de múltiplos de a² por camada nas janelas. O contraexemplo 315 é testado exatamente. O código não testa a validade assintótica de (1)–(3), não certifica a distribuição recíproca nem Lean, e não foi executado separadamente em Node.

Decisão: não investir mais na compensação de sinais INTERNA aos semiprimos como possível fonte de uma margem de ordem H: (2) exclui essa via, embora haja sinais negativos reais em escala finita. O problema restante neste setor é essencialmente uma soma positiva de pares primos com peso explícito; a região q>n ainda precisa de controle quantitativo suficiente. Outros núcleos pares podem fornecer compensação, mas não são controlados aqui. O orçamento R_Q não foi melhorado. Não há cota E_Q/H<2, limiar efetivo, revisão independente, certificação Lean ou reivindicação de originalidade científica. Legendre e RH permanecem em aberto. Apenas branch de pesquisa; sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
