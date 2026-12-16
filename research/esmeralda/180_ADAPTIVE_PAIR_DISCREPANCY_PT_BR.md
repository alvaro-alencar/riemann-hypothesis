# Etapa 180 — Discrepância adaptativa ao cofator no setor de par longo

16/12/2026. HEAD inicial 89d138279a5f1092470555660c2b4448efa78629 (179), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (182 à frente, zero atrás). Relidas 93, 94, 178, 179 e código 179; guia privado 0.0.7 consultado. Não se reivindica prioridade científica.

## 1. Resultado pontual

Notação da 179: H=2n+1, N=n+1, W(t)=30z²(1-z)², z=(t-n²)/H na janela aberta; A(t)=sum_{h|t} lambda(h)(log t-2log h)_+. Seja C um conjunto arbitrário de produtos D=p1 p2 p3 p4 de primos distintos em ordem crescente. M_C^+ soma W(t)A(t)_+ sobre t=D p q, n²<t<N², p4<p<q primos, D em C, (t,Q)=1. Se a,b,c,d são os logs dos quatro primos de D, u=2(a+b-c)_+, v=2(a+b-d)_+ e O(u,v) é a sobreposição da 179. Mantemos o mesmo nível B=floor(n^(1/20)) e a diagonal G2(B) da 93/179.

Ampliamos D<=n^(1/100) para D<=n^(1/3), sem alterar o termo principal:

    M_C^+/H <= (1/G2(B)) sum_{D in C} (4ab-O(u,v))/D
                 + O(n^(-1/90) log^6(2n)).                  (1)

Uniforme em C e Q. O resto para a faixa ampliada é pior que o resto n^(-7/50) log^6 n da 179 na faixa original; manter ambas as cotas.

## 2. Estimativa de pisos dependente de D

A condição de par longo é automática, pq>n²/D>D. Por 179(1), A_+=0 quando g=log(q/p)>=log D, logo p>n/D nos termos positivos e p<N/sqrt D pela ordem. Fixe I dentro de (n/D,N/sqrt D) e J=(Y1,Y2] da janela, comprimento h. Relaxe a ordem q>p só no majorante positivo. Para l1,l2<=B², conte inteiros x,y com x em I, Dxy em J, l1|x,l2|y. A contagem C(l1,l2) é a soma sobre x=l1 j em I de

    floor(Y2/(D l1 l2 j))-floor(Y1/(D l1 l2 j)).

O termo real é h/(D l1 l2) integral_I dx/x+O(1), pois o erro harmônico é O(h/(D l2 inf I))=O(1). Em blocos diádicos x~P, n/(2D)<=P<=N/sqrt D, fase f(j)=kY/(D l1 l2 j), j~P/l1, Y=Y1 ou Y2. A segunda derivada é positiva, comparável a kY l1²/(D l2 P³) com constantes absolutas. O teste de segunda derivada dá

    |sum_j exp(2pi i f(j))|
       << sqrt(k n²/(D l2 P)) + sqrt(D l2 P³/(k n² l1²)).

Em vez de substituir DP e P pelos piores extremos antes da discrepância, escolha o corte de Erdős–Turán

    K=floor(P D^(1/3) n^(-2/3)).

K>>n^(1/9), pois P>=n/(2D) e D<=n^(1/3). Portanto a discrepância absoluta é

    << P/K + sqrt(K n²/(D P)) + sqrt(D l2 P³/(n² l1²))
    << n^(2/3) D^(-1/3) + n^(1/2) B D^(-1/4).

Os dois primeiros termos se equilibram; o terceiro usa P<=N/sqrt D, l2<=B², l1>=1. O teste vale para qualquer subintervalo do bloco com comprimento limitado por P/l1. Integração de superníveis limita a soma de partes fracionárias centradas pela discrepância, e as meias unidades se cancelam entre Y1,Y2. Somando O(log n) blocos e o erro harmônico,

    C(l1,l2)=h/(D l1 l2) integral_I dx/x
       + O((n^(2/3) D^(-1/3) + n^(1/2) B D^(-1/4)) log(2n)).    (2)

O ganho é que o erro diminui com D.

## 3. Crivo e soma dos restos

Reutilizamos a derivação explícita da 93: para e livre de quadrados <=B², expandir 1_{e|xy} em 3^omega(e) termos de divisibilidade separada dá densidade g(e)=prod_{s|e}(2/s-1/s²), s primo. A forma quadrática de Selberg com pesos de módulo <=1, suporte <=B e lambda_1^sieve=1 majora os pares de primos >B. Aqui x>n/D>=n^(2/3), y>n²/(N sqrt D)>>n^(5/6) mesmo após relaxar a ordem. A diagonal é 1/G2(B), G2(B)=sum_{e<=B} mu²(e) prod_{s|e}g(s)/(1-g(s))=(1/2)log² B+O(log(2B)). A 93 foi relida, não auditada independentemente. Somar erros da forma quadrática custa O(B² log^4(2n)) pela cota sum_{i<=B}3^omega(i)<<B log²(2B). Assim,

    #{p,q primos: p em I, Dpq em J}
      <= h/(D G2(B)) integral_I dp/p
        + O(B² (n^(2/3) D^(-1/3) + n^(1/2) B D^(-1/4)) log^5(2n)). (3)

Use o perfil K(g) da 179 (não confundir com corte de frequências), g*=max(0,log(n²/(D p²))). |g-g*|<=2log(N/n); K(g)_+ é 6-Lipschitz, altura <=8a=O(log n) e número limitado de intervalos em cada supernível. Congelar g custa O(H/n) na soma física pois cada t tem representação ordenada única e W<=15/8. Integre (3) nos superníveis de W e K(g*)_+: a integral dos comprimentos de W é H; |dp/p|=dg/2 onde g*>0. A banda g*=0 tem largura log(N/n), custo normalizado O(a/(n D G2(B))) por D, somando O(1/n) pela série harmônica. A integral positiva da 179 é 8ab-2O(u,v); portanto o principal de (1) é preservado.

Os restos, multiplicados por O(log n) e divididos por H, são

    << log^6(2n) [ n^(-1/3) B² sum_{D<=n^(1/3)} D^(-1/3)
                  + n^(-1/2) B³ sum_{D<=n^(1/3)} D^(-1/4) ]
    << log^6(2n) [n^(-1/3+1/10+2/9) + n^(-1/2+3/20+1/4)]
     = O(n^(-1/90) log^6(2n)).

Só retiramos primalidade e Q em majorantes positivos. Para o erro somamos todos os inteiros D. Mais geralmente D<=n^alpha, B=floor(n^beta), alpha<1/2, beta>0, alpha+2beta<1: os expoentes são -1/3+2beta+2alpha/3 e -1/2+3beta+3alpha/4, ambos precisam ser negativos. beta=1/20 permite alpha<7/20. Escolhemos 1/3 por margem explícita, não por otimalidade.

## 4. Evidências executadas e fontes

adaptive_pair_discrepancy_180.js executado duas vezes em V8, saídas idênticas:
{"budgets":119491,"floors":5225,"pairs":4980}
119491 verificações de orçamentos em unidades inteiras 1/180; 5225 comparações de pisos com enumeração direta em janelas pequenas, 4980 pares contados com multiplicidade entre casos. Testes de pisos deliberadamente fora da faixa assintótica. A prova contínua dos expoentes está acima; os testes não verificam o crivo assintótico ou Lean.

Conferidos visualmente: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), p.374, Teorema III, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . URL alternativa de Erdős–Turán falhou, cópia Rényi abriu. Diagonal de crivo e perfil da 179 relidos, não revalidados independentemente. Incondicional quanto a RH, sob validade dessas entradas.

## 5. Decisão e limites

Ganho de domínio, não redução da massa observada. D>n^(1/3) fora de (1); nível menor amplia a faixa até perto de n^(1/2), mas piora o principal. Não obtivemos transporte do cancelamento assinado da 179 a primos, melhoria de R_Q, cota global E_Q/H<2, limiar efetivo, Lean ou revisão independente. Priorizar cancelamentos assinados efetivamente controlados. Legendre e RH em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
