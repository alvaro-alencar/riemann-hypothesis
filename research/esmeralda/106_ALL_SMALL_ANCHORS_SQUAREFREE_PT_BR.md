# Etapa 106 — Crivo quadrático assinado até as menores âncoras primas

13/12/2026. HEAD inicial e787f88cd4e1acee26a205986dd4802a24f4e322 (105); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 99, 104, 105. Nesta rodada removemos a hipótese p>log²(2N) e a dependência do orçamento de defeitos da 97 para o contraste S_w. A estimativa é incondicional quanto a RH, sujeita a revisão independente. Não se usa 65/77.

## 1. Resultado

N<=n<2N, H=2n+1, L=log log N, Z=N^(1/L²). Para TODOS os primos 2<=p<q<=Z, d=pq, t=dUV, U,V positivos ordenados, P^-(UV)>q, t livre de quadrados, n²<t<(n+1)², defina

    S_w^*(n;N)=sum lambda(V) W_n(t) tau(log(U/V)),
    W_n(t)=30 v²(1-v)², v=(t-n²)/H,
    tau(x)=max(0,min(2log p,log d-|x|)).

Para todo A>0 fixo,

    sup_{N<=n<2N} |S_w^*(n;N)|/H <<_A log^(-A) N.           (1)

Vale igualmente para qualquer seleção de pares de âncoras, inclusive variável com n (a prova soma as cotas em módulo por par). Para um primorial fixo Q, basta restringir p aos primos maiores que os fatores de Q. Não se afirma uniformidade para Q arbitrário. Pelo projetor de 99, essa é a parcela assinada real da paridade par dos setores livres de quadrados com as duas menores âncoras nessa faixa. Para t com quatro ou mais fatores a fórmula é a da 96/99; a condição tau>0 exclui U=1 ou V=1 assintoticamente (pois d=N^o(1)), logo não inclui semiprimos. Esta extensão não usa a pequena massa dos quadrados repetidos quando p>P0: para p,q pequenos ela não pode ser descartada por esse argumento. A restauração é feita COM sinais, via expansão quadrática, sem reclamar um erro pequeno da mera remoção de todos os não livres de quadrados.

## 2. Margem polinomial nas divisibilidades da etapa 105

Escolha delta=1/10000 e D=floor N^delta. Precisaremos de divisibilidades l1,l2<=D² q^k=N^(2delta+o(1)), onde k=O_A(L) é a profundidade de Bonferroni. Para N suficientemente grande cada l_i<=N^0.0005. O lema recíproco de 105 estende-se a essas divisibilidades; verificamos os expoentes a seguir em vez de aplicar automaticamente sua hipótese subpolinomial.

Em uma caixa diádica X<=v<=2X da banda [n/(2d l2),2(n+1)/l2], para T em [n²,(n+1)²], 1<=j<=N^0.01, temos X>=N^(0.9995-o(1)), X<<N/l2. Na fase jT/(d l1 l2 v), use lambda=mu*1_square, separando v=b²m com b<=N^0.01. A cauda custa O(X N^(-0.01)+sqrt X). No restante Y=X/b²>=N^0.979, F0=jT/(d l1 l2 X) satisfaz N^0.999<=F0<=N^1.011, para N grande; as constantes fixas e fatores subpolinomiais estão absorvidos pelas folgas.

Repita a identidade de Vaughan com W=floor N^0.1 de 105 (mu=2 mu_{<=W}-mu_{<=W}*mu_{<=W}*1+mu_{>W}*mu_{>W}*1). Tipo I: índice interno T1>=N^(0.779-o(1)), fase recíproca com segunda derivada comparável a F0/T1². O custo relativo O(sqrt(F0)/T1+1/sqrt(F0)) é N^(-0.27+o(1)) ou menor. Tipo II: M>=N^(0.4895-o(1)), D1>=W/2, MD1~Y. Após Cauchy-Schwarz no maior índice, correlação fora da diagonal com F~F0 |l-l'|/D1<=O(N^1.011), M/F<<Y/F0<<N^0.001. A desigualdade de diferenças com R=floor N^0.1 e segunda derivada na diferença dá

    |sum e(f(x))|²/M²
        << 1/R + sqrt(F R/M³) + sqrt(M/F)/sqrt R
        << N^(-0.0495+o(1)).

Com efeito, o expoente do segundo termo é (1.011+0.1-3*0.4895)/2=-0.17875, e o do terceiro é (0.001-0.1)/2=-0.0495. Diagonal O(N^o(1)/D1); a segunda raiz quadrada, do Cauchy-Schwarz exterior, dá economia pelo menos N^(-0.012+o(1)) sobre Y. Somar b pela convergência de sum b^-2 e acrescentar a cauda dá, em qualquer subintervalo J da banda original,

    sum_{v in J} lambda(v)e(jT/(d l1 l2 v)) << N^(0.99+o(1)).  (2)

A versão sem lambda segue de segunda derivada diretamente, pois X>=N^(0.9995-o(1)) e o parâmetro de fase tem as mesmas cotas F0. Aplicamos a discrepância de Erdős–Turán separadamente a lambda=+1 e -1 como em 105. O termo de truncamento é O(N/N^0.01); a soma harmônica das frequências custa apenas N^o(1). Assim, para cada camada 0<=s<2log p e intervalo (A0,B0] de largura h dentro da janela, o número assinado de testemunhas divisíveis por l1,l2, ANTES dos filtros, é

    lambda(l2) h/(d l1 l2) sum_{V_-/l2 < v < V_+/l2} lambda(v)/v
         + O(N^(0.99+o(1))),                             (3)

com V_-=n exp(s/2)/d, V_+=n exp(-s/2). O congelamento das duas fronteiras custa O(1) valores de V, cada um com O(1) parceiros, como em 105; extremos inteiros em t custam no máximo N^o(1). A soma harmônica assinada é O_B((1+log d)/log^B N), para todo B fixo, por TNP clássico para mu, convolução de lambda e Abel, pois o menor argumento é >=N^(0.999-o(1)). Sem lambda o principal é h log(V_+/V_-)/(d l1 l2), com erro O(N^(0.99+o(1))) (o arredondamento da soma harmônica custa O(h/(d l1 V_-))=O(1)). Todos os restos são uniformes.

## 3. Expansão dos quadrados, sem excluir p,q pequenos

Na região rugosa, p,q não dividem UV, e mu²(t)=mu²(UV). Seja r a quantidade de primos <=q que dividem UV. A identidade exata é

    1_{r=0} mu²(UV)
      = 1_{r=0} sum_{a²|UV, P^-(a)>q} mu(a).

Trunque a<=D. O erro absoluto é majorado por sum_{a>D,a²|UV}1. Para cada t na janela e par p,q, a multiplicidade de (U,V) é <=tau_div(t)=N^o(1). Como a²|t, a quantidade de pares (a,t) com a>D é O(N/D+N^(2/3)): até Y0=floor N^(2/3) some H/a²+1; acima de Y0 escreva t=a²m, m<<N^(2/3), e para cada m há no máximo um a no intervalo aberto de comprimento 1/sqrt(m). Com extremos semiabertos o mesmo vale. Portanto, mesmo somando todos os pares p,q (Z²=N^o(1)), e pesos log p e W limitados por N^o(1), a cauda custa O(N^(1-delta+o(1))). Este argumento conta representações, não supõe independência; é o mesmo princípio elementar de 35, sem usar sua cota de primos nem 97.

Para cada a livre de quadrados e P^-(a)>q, use, para cada primo rho|a,

    1_{rho²|UV} =
      1_{rho²|U}+1_{rho²|V}+1_{rho|U,rho|V}
      -1_{rho²|U,rho|V}-1_{rho|U,rho²|V}.                (4)

Prova: união dos três primeiros eventos, com interseção dos dois primeiros contida no terceiro; a dupla interseção cancela a tripla. O produto das expansões tem <=5^omega(a) termos, l_i<=a². A soma absoluta dos coeficientes com peso 1/(l1l2) é

    G_abs(a)=prod_{rho|a}(3/rho²+2/rho³).

O principal na contagem POSITIVA conserva os sinais internos e tem densidade

    G(a)=prod_{rho|a}(3/rho²-2/rho³).

Ambas as somas sobre a livre de quadrados são O(1) por convergência do produto de Euler. As potências 2 e 3 nos denominadores são essenciais: substituir o crivo quadrático por um crivo de rho|UV daria uma perda logarítmica.

## 4. Bonferroni simultâneo e fechamento

Escolha k=2 ceil(C_B L) par. Escreva P_k(r)=sum_{j=0}^k (-1)^j binom(r,j). Temos 0<=P_k(r)-1_{r=0}<=binom(r,k). Aproxime o filtro rugoso DEPOIS de truncar a. O erro em módulo, para cada camada, é majorado por

    sum_{a<=D, sf(a), P^-(a)>q} sum_{a²|UV} binom(r,k).

Cada e livre de quadrados, com k primos <=q, em binom(r,k) é expandido usando 1_{rho|UV}=1_{rho|U}+1_{rho|V}-1_{rho|U,rho|V}. Os primos de e e a são DISJUNTOS, logo as densidades principais multiplicam-se e as divisibilidades satisfazem l_i<=a² e<=D² q^k, exatamente a faixa de (2). A quantidade de termos de a,e juntos é <=D * N^o(1) (5^omega(a) e 3^k q^k), inclusive para o polinômio P_k. Os restos de (3) custam N^(0.9901+o(1)), mesmo depois de somar pares p,q e integrar camadas.

No erro positivo conserve os sinais internos: o principal é h log(V_+/V_-)/d vezes

    sum_a G(a) * sum_{omega(e)=k,P^+(e)<=q} prod_{rho|e}(2/rho-1/rho²)
       << (sum_{rho<=q} 2/rho)^k/k!.

Por Mertens e Stirling, escolhendo C_B suficientemente grande obtemos O_B(log^(-B) N) para B arbitrário. Se k exceder a quantidade de primos, a soma é zero. Para a soma assinada truncada use (3): o total de coeficientes absolutos ponderados por 1/(l1l2) é <=sum_a G_abs(a) * prod_{rho<=q}(1+2/rho+1/rho²)<<log²(2q). Por camada e par, o principal assinado é, em módulo,

    <<_B H(1+log d) log²(2q)/(d log^B N).

O erro positivo de Bonferroni é <<_B H log d/(d log^B N) mais o resto já contabilizado. Integre s (até 2log p) e os superníveis do kernel (intervalos, altura <=15/8), some 1/(pq) via Mertens e use log d,log p,log q=O(log N). Escolha B>A+6. Os restos de potência N^(0.9901+o(1)) e N^(1-delta+o(1)) são o(H/log^A N). Isto prova (1) COM liberdade de quadrados, para todas as menores âncoras, e sem recorrer ao orçamento 97. Não há necessidade de supor que a contribuição dos repetidos seja pequena antes da projeção. O argumento não controla a contribuição assinada de t não livre de quadrados em E_Q; ela é outro setor.

## 5. Fontes e testes

Fontes primárias reconferidas visualmente: Green e Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), p.1864 (1.1) e p.1877 (Vaughan), https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf . Usamos apenas esses ingredientes clássicos; a extensão de expoentes e o crivo simultâneo são deduções aqui documentadas, sem alegação de prioridade bibliográfica.

Executado o corpo run do arquivo squarefree_signed_anchor_test.js em V8, duas versões, a última com checagem explícita de segurança dos acumuladores. Saída da versão publicada:

{
  "local": 72000,
  "density": 5,
  "products": 144000,
  "truncChecks": 20859,
  "bonf": 115200,
  "witnesses": 22219,
  "windowChecks": 1230,
  "tailChecks": 740
}

Testes inteiros: indicador local (4), produto por a, densidades exatas por resíduos módulo rho², truncamento quadrático, desigualdades de Bonferroni, projetor em janelas reais e erro do crivo simultâneo com kernel inteiro e camadas s=log(ell). A decomposição da cauda é testada por contagem direta de representações. As somas de pesos verificadas cabem abaixo de 2^53. Não são testes do regime assintótico nem certificação das estimativas analíticas; não se executou Lean nem revisão externa.

## 6. Saldo e limites

Ganho: removemos a hipótese inferior p>P0 de 105 e obtemos economia logarítmica arbitrária também no modelo livre de quadrados, não apenas no relaxado. O método utiliza a folga de potência da discrepância para absorver divisibilidades quadráticas. A extensão para q=N^c fixo falha ainda no truncamento de Bonferroni (q^k deixa de ser subpolinomial). Não se resolveu C_w com dois sinais, semiprimos, setores não livres de quadrados ou R_Q de quadrados próprios (distinto do filtro mu²(t)). Sem limiar efetivo, revisão independente, originalidade estabelecida ou certificação Lean. Não se conclui E_Q/H<2, Legendre ou RH. Sem merge, force, PR upstream ou build remoto solicitado.
