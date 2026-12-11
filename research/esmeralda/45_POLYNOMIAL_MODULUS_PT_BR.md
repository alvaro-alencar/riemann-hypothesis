# Etapa 45 — Módulos polinomiais para o crivo centrado: extensão da energia assinada

10/12/2026. Base c2216d04c2898b85313f77c85bbef8f1c8724deb (Etapa 44, publicada por outra rodada enquanto esta investigação estava em andamento). Preservamos integralmente a Etapa 44 e seu código. Esta etapa amplia a uniformidade do módulo, combinando a diagonal assinada e a economia de densidade ali demonstradas com novos orçamentos. Demonstração em texto incondicional, ainda não revisada independentemente; não é prova de Legendre, RH ou alegação de prioridade.

## 1. Resultado

Escreva X=n², H=2n+1, W_n(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, L=log log n. Como nas Etapas 42–44,

    A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²),
    F_Q(n)=sum_{(t,Q)=1} mu²(t) W_n(t) A(t),
    rho(Q)=phi(Q)/Q,
    B(Q)=prod_{p|Q}(1-1/p+1/p²).

Propomos e demonstramos as seguintes extensões uniformes, sem RH:

(a) Para qualquer beta fixo em (0,1), 1<=Q<=exp((log n)^beta),

    F_Q(n)=2H+O_beta(H rho(Q)/sqrt L).

(b) Para 1<=Q<=n^(1/20),

    F_Q(n)=2H+O(H rho(Q)).

Constantes dependem do kernel fixado, e em (a) de beta. A segunda estimativa só implica erro o(H) para módulos com rho(Q)->0; não é assíntota para todos os módulos polinomiais. Não reivindicamos que 1/20 seja o maior expoente possível.

Corolários: com Q_z=prod_{p<=z}p, escolha z=floor((log n)^beta/2), beta<1 fixo; o PNT garante Q_z admissível em (a), e Mertens dá rho(Q_z) asymp 1/L. Logo F_Q=2H+O_beta(H/L^(3/2)). Para z=floor(log n/40), o PNT (theta(z)<=2z para z grande) garante Q_z<=n^(1/20), e (b) dá F_Q=2H+O(H/L). Este é um corte até um múltiplo de log n, não até n^c.

## 2. Expansão exata e cauda física

Usamos a expansão da Etapa 42. Na janela aberta entre quadrados, cada divisor curto d<=n corresponde ao longo m>n. Como mu²(dm)lambda(d)=mu(d)mu²(m)1_{(d,m)=1}, expanda o indicador de coprimalidade por sum_{k|d,m}mu(k), escreva d=k u,m=k v, e expanda mu²(v) por sum_{a²|v}mu(a). Só k,a livres de quadrados contribuem. Para k coprimo com Q, M=kQ, a coprimo com M, e|rad(M), b=a²e, a variável física é t=k²bui; o coeficiente exterior é f_M(u)=mu(u)1_{(u,M)=1}, u<=U=n/k. Os pesos adicionais são mu(a)mu(e). Escreva Y0=H/k², Z0=X/k².

Trunque k,a<=T=floor((log n)^80) ANTES de expandir a coprimalidade interna em e. Como na Etapa 42, a cauda está suportada em t divisível por s² com s>T; há O(H/T+n^(2/3)) inteiros assim na janela, contando múltiplos para s<=n^(2/3) e cofatores para os maiores s. Por inteiro o peso absoluto da expansão é O(log n tau(t)^3). O teorema de Shiu para tau^6 (tau(p^j)^6<=64^j, tau^6(t)<<_eps t^eps, H>=X^(1/3)) limita sua soma na janela por O(H(log n)^63), usando Mertens. Cauchy-Schwarz limita a cauda por

    O(H(log n)^(-15/2)+n^(5/6)(log n)^(65/2)).

É o(H/L^A) para qualquer A fixo, independente de Q. Não é necessário aplicar Shiu com módulo crescente. Referência: Nair e Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (enunciado reproduzido na primeira página, também conferido nas etapas anteriores).

## 3. Modo zero: melhorar a dependência de Mertens restrita

O modo zero da Etapa 43 utilizava a cota grosseira M para o produto de Euler dos recíprocos de inteiros M-rugosos no sentido de terem todos os fatores dividindo M. Aqui distinguimos explicitamente os inteiros M-smooth, isto é, todos os seus fatores primos dividem M. Uniformemente em M>=1,

    sum_{r M-smooth}1/r = prod_{p|M}(1-1/p)^-1
        << 1+log log(3M),
    sum_{r M-smooth} r^-1/2 = prod_{p|M}(1-p^-1/2)^-1
        <= exp(C sqrt(log(3M))).

Para verificar, separe p<=y0=max(3,log(3M)) dos maiores. Para o primeiro produto use Mertens até y0 e, acima, sum 1/p<=log M/(y0 log y0). Para o segundo, a soma de p^-1/2 até y0 é O(sqrt y0) mesmo sobre todos os inteiros, e a cauda <=log M/(sqrt(y0) log y0). Tome logaritmos. Em particular rho(M)>>1/(1+log log(3M)).

Pela identidade f_M=mu*1_{M-smooth}, divida em r<=sqrt y e r>sqrt y para y>=U/2>=n/(2T). Usando o limite clássico de Mertens para mu, Mert(y)<<y exp(-c sqrt(log y)), o primeiro trecho é

    O(y exp(-c' sqrt(log y))(1+log log(3M))),

e o segundo é O(y^(3/4) exp(C sqrt(log(3M)))). Em ambas as faixas do enunciado M<=n para n grande; como log M=O(log y), ambos são O(y exp(-c'' sqrt(log y))) uniformemente em M. A cota clássica é incondicional; fonte consultada: Leong et al., On some effective results involving zeros of the Riemann zeta function, https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/on-some-effective-results-involving-zeros-of-the-riemann-zeta-function/8D885EAF542CEA62250CDF37719DC7B0 . Mertens para produtos de primos: https://mathworld.wolfram.com/MertensConstant.html . Não usamos RH nem o limite mais forte de Korobov–Vinogradov.

Consequentemente as caudas em U de sum f_M(u)/u e sum f_M(u)log u/u são O_A((log n)^-A) para todo A fixo, por soma parcial. A série em s=1 de f_M=1/zeta(s) prod_{p|M}(1-p^-s)^-1 tem zero e derivada M/phi(M). Restaurar a>T no modo zero custa O(H(log n)^3/T), pela soma harmônica trivial em u e sum_{e|rad M}1/e<=1+log M. A densidade interna restaurada é delta(M)=zeta(2)^-1 prod_{p|M}p/(p+1). O modo zero por k é

    2Y0 zeta(2)^-1 prod_{p|M}(1-p^-2)^-1

com erro O_A(Y0(log n)^-A), além da restauração já tratada. A integral do log é 2log U+O(1/n), e uma potência de cauda adicional absorve log U. Restaurar k>T no termo principal custa O(H/T). A identidade de Euler da Etapa 42, somando k livres de quadrados coprimos com Q, dá exatamente 2H. Todos os erros acima são o(H/L^A) para qualquer A fixo.

## 4. Energia assinada, corte comum e densidade

Poisson em i dá, para b=a²e, modos h com amplitude

    c_{b,h}(u)=Y0/(bu) ghat_u(hY0/(bu)),
    g_u(v)=w(v)log((X+Hv)/(k²u²)),
    fase exp(-2pi i (h/b) Z0/u).

Em bloco u~R ponha x=R/Y0, L_R=1+|log(U/R)|. As integrações por partes e a variação total das Etapas 42–44 dão

    sup|c_{b,h}|+var(c_{b,h}) << L_R/(b x)(1+|h|/(b x))^-2.

A razão H/X=O(1/n) e as derivadas do kernel são independentes de k e b. Para h!=0, mantenha um corte COMUM na frequência racional nu=h/b. A amplitude agrupada para nu com denominador reduzido q é (Y0/u)ghat_u(nu Y0/u) C_q, em que

    C_q=sum_{a,e:q|a²e}mu(a)mu(e)/(a²e)=A_0(q_0) D(q_1),

com q_1|rad(M), (q_0,M)=1, q=q_0q_1. Aqui A_0(d)=sum_{a<=T,(a,M)=1,d|a²}mu(a)/a² e D(v)=mu(v)/v prod_{p|M,p not dividing v}(1-1/p). A Etapa 44 demonstrou sum_v v |D(v)|²=B(M). Uma cota direta para a outra parte é |A_0(d)|<=zeta(2)/rad(d)^2 (os expoentes de d são <=2), portanto sum_d d |A_0(d)|²<=zeta(2)^2 prod_p(1+p^-2+p^-3)<<1. Logo sum_q q |C_q|²<<B(M). Somar numeradores por comparação com a integral de (1+|j|/(q x))^-4 dá energia das amplitudes distintas O(V_R), com

    V_R=L_R² (Y0/R) B(M).

Como B(M)/rho(M)=prod_{p|M}(1+1/(p(p-1))) é limitado, B(M) asymp rho(M), com constantes absolutas.

Fixado o conjunto Pset de primos de dilatação, escreva S=sum_{p em Pset}1/p, P=max Pset. Vamos verificar nas seções 5 e 6 que há ausência de ressonâncias entre p!=q, que o total de correlações não ressonantes por par de dilatações é E_R, e que P² E_R=o(R S V_R). Segue

    sum_u |z(u)|² << R V_R+O(E_R),
    sum_m |z(pm)|² << (R/p)V_R+O(E_R),
    |sum_m z(pm) conj(z(qm))| << E_R, p!=q,

onde z(u) é a soma truncada de modos com suporte no bloco ou subintervalo.

O argumento de Kátai com densidade da Etapa 44 funciona também com os novos parâmetros. Se omega_P(u)=sum_{p em Pset,p|u}1, para N=floor(2R), p não dividindo M, a contagem de múltiplos coprimos é N rho(M)/d+O(2^omega(M)) para d coprimo com M. Expandir o quadrado fornece

    sum_{u<=N,(u,M)=1} (omega_P(u)-S)^2
        = N rho(M)(S-sum_p p^-2)+O(2^omega(M)(P+S)^2).

Nos regimes abaixo o erro é o(R rho(M) S). Também sum_{u<=2R}|f_M(u)|²<<R rho(M). Inserir omega_P por Cauchy-Schwarz custa O(R sqrt(rho(M) S V_R)). Substituir f_M(pm) por f_M(p)f_M(m) só falha quando p|m; o número de pares excepcionais coprimos é <=2R rho(M)sum_p p^-2+O(P 2^omega(M))<<R rho(M). Cauchy-Schwarz sobre estes pares e as cotas diagonais dão o mesmo orçamento. Na soma principal, a norma quadrática de sum_p f_M(p)z(pm) é O(R S V_R+P² E_R)=O(R S V_R); a norma de f_M no suporte m<=2R é O(sqrt(R rho(M))). Dividindo por S, obtemos

    |sum_u f_M(u)z(u)| << R sqrt(rho(M) V_R/S)
                       << L_R sqrt(RY0) rho(M)/sqrt S.

Somar diadicamente custa O(sqrt(UY0)rho(M)/sqrt S), pois sum_R sqrt(R)(1+log(U/R))<<sqrt U. Somar k, usando rho(kQ)<=rho(Q) e sum k^-3/2<infinito, custa O(H rho(Q)/sqrt S). As ferramentas de entrada são o argumento clássico de Kátai (Bergelson et al., DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108) e as estimativas de segunda derivada de van der Corput, Graham e Kolesnik, Theorem 2.2, como verificadas nas Etapas 30, 42–44. Não atribuímos a esses autores esta extensão de uniformidade.

## 5. Regime subexponencial arbitrário beta<1

Para (a), fixe gamma=(1+beta)/2<1 e V=exp((log n)^gamma). Para n grande T,M<=V, b<=V³ e há <=V³ escolhas k,a,e. Use corte de frequências |nu|<=K=floor(V^12), corte pequeno u<=n/V^12, Pset os primos V^16<p<=P=floor(n^(1/16)). Mertens dá S=(1-gamma)L+O(1). O corte comum implica |h|<=bK<=V^15, portanto p>b,|h|. A cota absoluta por u dos modos não nulos é O((ub/Y0)(1+log(U/u))), e a cauda |h/b|>K é O(u(1+log(U/u))/(Y0K)). Somando, o corte pequeno custa O(n V^-15), e a cauda alta O(n V^-9), como na Etapa 44. Ambos são o(H/L^A) para todo A fixo.

Nos blocos restantes R>=n/(2V^12), R<=n. Para correlação de z(pm) e z(qm), o suporte comum implica p/q em [1/2,2], m~R/p. A fase de um par de modos é -Z0(h/(bp)-j/(cq))/m. Para p!=q não há ressonância, pois hcq=jbp implicaria p|hc, impossível. Para p=q, as ressonâncias são as frequências racionais iguais; para a energia não dilatada tome p=q=1. Caso não ressonante, N0=|hcq-jbp|>=1, N0<=3V^18 p. Van der Corput, seguido de soma parcial ponderada, dá por par de modos, antes da ponderação,

    O(sqrt(Z0 N0/(bc p R))+sqrt(bc R³/(Z0 N0 p))) << sqrt(n) V^15.

Aqui Y0>=n/V², Z0>=n²/V². Os supremos e variações das amplitudes são O(V^13), e há O(V^17) modos para k fixo; logo E_R=O(sqrt n V^75)=n^(1/2+o(1)). Não se esconde potência de P nesta estimativa. Temos R V_R>=Y0 rho(M)>=n/V³=n^(1-o(1)). P² E_R=n^(5/8+o(1)) é absorvido por R S V_R. Os erros da variância e dos pares excepcionais da seção 4 são absorvidos pois 2^omega(M)<=M<=V, R rho(M)>=n/(2V^13). Com S asymp_beta L, a seção 4 fornece a cota (a), e os erros anteriores são absorvidos porque rho(Q)>>1/L.

## 6. Regime polinomial: orçamento com folga

Para (b), Q<=n^(1/20), usamos a cota clássica tau(j)<<_eps j^eps para todo eps>0; como M=kQ<=n^(1/20+o(1)), o número de divisores e de rad(M) é n^o(1), e não precisa ser majorado por M. T=(log n)^80 e os fatores a,k são n^o(1). Consequentemente

    b,c<=n^(1/20+o(1)),
    # escolhas k,a,e = n^o(1),
    Y0=n^(1+o(1)), Z0=n^(2+o(1)), U=n^(1+o(1)).

Todos os o(1) aqui são uniformes nos Q admissíveis, pela cota de divisor com eps arbitrário e T explícito. Em particular não ocultam potências de P. Escolhemos:

    u pequeno <=n^(1-1/30);
    frequência racional |nu|<=K=floor(n^(1/200));
    Pset = {p primo: n^(1/16)<p<=floor(n^(1/12))}.

Pelo segundo teorema de Mertens, S tende a log((1/12)/(1/16))=log(4/3)>0. Agora a soma de recíprocos NÃO é da ordem L. A cauda alta custa O(n^(1-1/200+o(1))) pois o custo por denominador após somar u<=U é O(n/K) e o número de denominadores é n^o(1). A faixa pequena custa O(n^(1-2/30+1/20+o(1)))=O(n^(59/60+o(1))). Isto segue da cota absoluta por u usada na seção 5, somando u até o corte e b/Y0<=n^(-1+1/20+o(1)). Ambos são o(H/L^A) para todo A fixo.

Para modos mantidos, |h|<=bK<=n^(1/20+1/200+o(1))=n^(11/200+o(1)), menor que n^(1/16); p>b e p>|h|, logo não há ressonância proibida. A expansão dos modos tem n^(1/20+1/200+o(1)) termos por k, pois para cada b há O(bK) inteiros h. Nos blocos restantes R>=n^(1-1/30)/2. Na correlação não ressonante, N0<=O(n^(2/20+1/200+o(1)) p). O teste de segunda derivada da seção 5 dá por par não ponderado

    n^(1/2+(2/20+1/200+1/30)/2+o(1))
       + n^(1/2+1/20+o(1)).

De fato Z0<=n², bc>=1 e R>=n^(1-1/30)/2 para o primeiro termo; bc<=n^(2/20+o(1)), Z0=n^(2+o(1)), N0,p>=1, R<=n, para o segundo. Supremos e variações das amplitudes são O(n^(1/30+o(1))) porque Y0/R<=O(n^(1/30)), b>=1 e L_R=O(log n). Soma parcial do produto custa n^(2/30+o(1)); somar todos os pares custa n^(2(1/20+1/200)+o(1)). Logo

    E_R << n^(179/240+o(1)),      P² E_R << n^(73/80+o(1)).

Os expoentes são verificados em inteiros no script. R V_R>=Y0 rho(M)=n^(1-o(1)); a cota rho(M)>>1/L foi provada na seção 3. Portanto P² E_R=o(R S V_R). Para a variância, 2^omega(M)<=tau(M)=n^o(1), e P²=n^(1/6+o(1)); o erro é o(R rho(M) S) pois R>=n^(29/30)/2. A contagem dos pares excepcionais P 2^omega(M) também é o(R rho(M)). As estimativas da seção 4 aplicam-se e dão O(H rho(Q)) pois S asymp 1. As demais caudas são o(H/L), e rho(Q)>>1/L. Isso conclui (b).

O uso de tau(M)=n^o(1), em vez do número inteiro M como limite de quantidade de divisores, é necessário para o expoente 1/20 adotado. As cotas com n^o(1) têm folgas de potência explícitas; não são alegações de uniformidade além das faixas declaradas.

## 7. Consequência aritmética e limite

Para t livre de quadrados, a projeção ímpar de A(t) é Lambda(t), pela Etapa 35. Assim, para primorial Q_z com z<n²,

    F_Q(n)=sum_{p primo} W_n(p)log p + E_Q^sf(n),

onde E_Q^sf é a soma assinada de A(t) sobre compostos livres de quadrados de paridade par coprimos com Q. Subtrair F_1-F_{Q_z} elimina, em soma ASSINADA, o setor com algum fator primo <=z, com erro o(H). A extensão de rugosidade é até (log n)^beta, beta<1 arbitrário fixo, e até (log n)/40. Em eventual janela vazia E_Q^sf(n)=2H+o(H). Não temos cota limsup E_Q^sf/H<2. O ganho de potência ocorre no orçamento das correlações e na admissibilidade do módulo Q, não no erro final da soma que interessa a Legendre. O primorial até n^c teria log Q~n^c, fora desta faixa. Para atingir esse corte é preciso uma técnica de crivo truncado que mantenha a diagonal assinada e uma nova estimativa de erros, ou outro mecanismo aritmético sensível à paridade.

## 8. Testes e status

A função run do novo arquivo polynomial_modulus_test.js foi efetivamente executada em V8 nesta rodada. Verificações em BigInt: 40 configurações da fatorização e energia assinadas, agrupamento de frequências racionais com corte comum, contagem de coprimos e variância restrita, orçamento exato dos expoentes e identidades locais de densidade. O código anterior da Etapa 44 não foi substituído. O arquivo publicado é construído da representação textual da função executada; a leitura após publicação verifica sua correspondência. Não se alega execução de Node separada, certificação das estimativas analíticas ou hash local não calculado.

Main e prova upstream preservadas, sem PR, merge ou gasto externo. Legendre permanece em aberto. Demonstração em texto, formalização Lean, revisão independente, prioridade científica e limiar efetivo pendentes.
