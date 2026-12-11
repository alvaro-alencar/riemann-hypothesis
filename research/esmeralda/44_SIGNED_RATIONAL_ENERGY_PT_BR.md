# Etapa 44 — Energia racional assinada e densidade no argumento de Kátai

10/12/2026. Base e16fbe5c689926faf0335096cbff39e1e5c3d634, Etapa 43, lida junto com as Etapas 40 e 42. Proposição analítica em texto, incondicional quanto a RH, sujeita a revisão independente. Não é prova de Legendre/RH nem alegação de prioridade. A alteração é na diagonal racional e nas duas aplicações de Cauchy-Schwarz, não em uma hipótese nova de cancelamento de Möbius.

## 1. Proposição

Mantenha X=n², H=2n+1, w(v)=30v²(1-v)² em [0,1], zero fora, W_n(t)=w((t-X)/H), L=log log n, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²). Escreva

    F_Q(n)=sum_{(t,Q)=1} mu²(t) W_n(t) A(t),
    rho(Q)=phi(Q)/Q,
    B(Q)=prod_{p|Q}(1-1/p+1/p²).

Na mesma faixa da Etapa 43, 1<=Q<=exp((log n)^(1/4)), afirmamos uniformemente

    F_Q(n)=2H+O(H rho(Q)/sqrt(L)).

Em particular, para Q_z primorial e z=floor((log n)^(1/5)), a fronteira está na faixa permitida por log Q_z<=z log z. Mertens dá rho(Q_z) asymp 1/L, logo F_{Q_z}(n)=2H+O(H/L^(3/2)). Também é permitido z=floor((log n)^(1/4)/2) pelo PNT. Não se alega que os cortes tenham utilidade numérica para n moderado.

## 2. Diagonal assinada: fator local decrescente

Use a expansão e a truncagem física k,a<=T=floor((log n)^80) das Etapas 42–43. Fixe k quadrado-livre coprimo com Q, M=kQ, U=n/k, Y0=H/k², Z0=X/k². A soma dos modos não nulos de Poisson é a soma sobre a quadrado-livre <=T coprimo com M, e|rad(M), h!=0, com b=a²e e amplitude

    mu(a)mu(e) Y0/(b u) ghat_u(hY0/(b u)),
    g_u(v)=w(v)log((X+Hv)/(k²u²)),

e fase exp(-2pi i (h/b) Z0/u). Fixe r=h/b=j/d em forma reduzida (d positivo). Para r não nulo, a amplitude agrupada é exatamente

    Y0/u ghat_u(rY0/u) gamma(d),
    gamma(d)=sum_{a,e:d|a²e} mu(a)mu(e)/(a²e).

Não há dependência adicional do numerador j em gamma. A decomposição d=d_a d_e, com (d_a,M)=1 e todos os primos de d_e dividindo M, é única. Se d_e não divide rad(M), gamma=0; caso contrário

    gamma(d)=beta(d_a) alpha(d_e),
    beta(s)=sum_{a<=T,(a,M)=1,s|a²} mu(a)/a²,
    alpha(t)=mu(t)/t * prod_{p|M,p not dividing t}(1-1/p).

Esta fatoração usa a coprimalidade exata de a e e e a soma COMPLETA sobre e, não exige remover a truncagem em a. Logo

    sum_{t|rad(M)} t alpha(t)^2
       = prod_{p|M}((1-1/p)^2+1/p)=B(M).

O sinal cruzado -2/p foi perdido na majoração anterior. Além disso,

    sum_s s beta(s)^2
       <= sum_{a,a' squarefree} sigma(gcd(a,a')²)/(a² a'²)
       = prod_p(1+2/p²+(1+p+p²)/p^4)<infinito.

A primeira desigualdade segue ao expandir e majorar somente os pesos mu(a)mu(a') por módulo; sigma(m)=sum_{s|m}s. O produto converge absolutamente. Assim sum_d d gamma(d)^2 << B(M), com constante absoluta, uniforme em T e M. Observe

    rho(M)<=B(M)<=rho(M)*prod_p(1+1/(p(p-1)))<<rho(M).

Não se somam módulos dos pesos mu(e) antes do agrupamento.

No bloco u~R<=U, x=R/Y0 e L_R=1+|log(U/R)|, a cota de Fourier e variação total das Etapas 42–43 fornece, para a amplitude agrupada a_r,

    sup|a_r|+var(a_r) << L_R |gamma(d)|/x * (1+|r|/x)^(-2).

Por comparação integral, sum_{j!=0}(1+|j|/(d x))^-4 << d x, descartando apenas a condição (j,d)=1. Logo a energia conjunta dos supremos ao quadrado (e também das variações) é

    sum_{r!=0}(sup|a_r|+var(a_r))² << L_R² Y0/R * B(M) =: V_R.

A estimativa vale para qualquer conjunto comum de frequências r; não para um corte arbitrário em h diferente por denominador. Exemplo: a=1, M=2, r=1 recebe coeficiente 1-1/2=1/2; cortar |h|<=1 antes de agrupar deixa 1, não 1/2.

## 3. Orçamento do corte comum e correlações

Use V=exp((log n)^(1/3)) da Etapa 43. Trunque agora 0<|r|<=K0=floor(V^12), preservando integralmente todos os modos h/b coincidentes. Como b<=V³, |h|<=V^15. O novo erro de cauda por denominador e por u é << L_u (u/Y0)/K0, com L_u=1+log(U/u), pela soma dos h acima de bK0 (a cota de segunda ordem vale para todo h). Somando u<=U e as <=V³ escolhas k,a,e, obtemos O(n V^-9), pois U²/Y0=n²/H=O(n). A faixa u<=n/V^12 é descartada como na Etapa 43, custo O(n V^-15). Estes cortes são explícitos; não se reutiliza um corte absoluto em h que destrua alpha.

Escolha os primos V^16<p<=P=floor(n^(1/16)), S=sum_p 1/p=(2/3)L+O(1). Todos superam M, b, |h|. Nos blocos restantes R=n^(1+o(1)), Y0=n^(1+o(1)), Z0=n^(2+o(1)), e todos os denominadores e numeradores são n^o(1). Para p!=q, a equação h c q=j b p com h,j!=0 é impossível (p não divide h c q). A correlação tem suporte apenas quando p/q em [1/2,2]. A fase não ressonante -Z0(h/(bp)-j/(cq))/m, m~R/p, tem teste de segunda derivada exatamente como na Etapa 43: se N=|hcq-jbp|>=1, o limite é

    O(sqrt(Z0 N/(bc p R)) + sqrt(bc R³/(Z0 N p))) = n^(1/2+o(1)),

pois N<<V^18 p. Número de pares de modos e amplitudes/variações custam n^o(1) uniformemente, sem potência escondida de P. Para p=q e p=q=1 agrupamos os termos ressonantes r=r' ANTES de majorar a diagonal. Para z(u) a soma truncada, com suporte no bloco ou intervalo parcial, segue

    sum_u |z(u)|² << R V_R + O(n^(1/2+o(1))),
    sum_m |z(pm)|² << (R/p) V_R + O(n^(1/2+o(1))),
    |sum_m z(pm) conj(z(qm))| << n^(1/2+o(1)), p!=q.

Aqui R V_R>=Y0 rho(M)>=Y0/M=n^(1-o(1)), logo os erros de P² pares (<=n^(5/8+o(1))) são absorvidos por R V_R S. O teste de segunda derivada é incondicional.

## 4. Segunda economia: densidade da variável de Möbius

Seja f(u)=mu(u)1_{(u,M)=1}, omega_P(u)=sum_{p escolhido,p|u}1. Em vez de usar toda a população de u na inserção de omega_P, restrinja aos coprimos com M. Para todo d coprimo com M (em particular d=p,pq,p²),

    #{u<=N:d|u,(u,M)=1}=N rho(M)/d+O(2^omega(M)),

por inclusão-exclusão. Para N=floor(2R), a expansão exata dos dois momentos dá

    sum_{u<=N,(u,M)=1}(omega_P(u)-S)^2
      = N rho(M)(S-sum_p p^-2)
        + O(2^omega(M)(P+S)^2)
      << R rho(M) S.

O erro é n^(1/8+o(1)), absorvido pois R rho(M)>=R/M=n^(1-o(1)). Também sum_{u<=2R}|f(u)|²<<R rho(M). Cauchy-Schwarz ao inserir omega_P custa O(R sqrt(rho(M) S V_R)).

Ao escrever u=pm, f(pm)=f(p)f(m) quando p não divide m. Quando p|m, f(pm)=0; o erro só pode ocorrer para (m,M)=1. O número de pares excepcionais com m<=2R/p é <=2R rho(M) sum_p p^-2+O(P 2^omega(M))<<R rho(M). Cauchy-Schwarz sobre esses pares e a soma das diagonais dilatadas dão novamente O(R sqrt(rho(M) S V_R)). Assim

    S sum_u f(u) z(u)
       = sum_m f(m) sum_p f(p) z(pm)
           + O(R sqrt(rho(M) S V_R)).

A norma quadrática da soma interna é O(R S V_R), pela seção 3; a norma de f no suporte m<=2R é O(sqrt(R rho(M))). Dividir por S fornece

    |sum_u f(u)z(u)| << R sqrt(rho(M) V_R/L)
                      << L_R sqrt(R Y0) rho(M)/sqrt L.

Nenhuma hipótese de distribuição de mu em intervalos curtos. O ganho vem da densidade exata dos coprimos e da diagonal assinada, não de independência presumida dos sinais. A soma diádica custa O(sqrt(U Y0) rho(M)/sqrt L). Como rho(kQ)<=rho(Q) e sum_k k^-3/2 converge, a soma dos k custa O(H rho(Q)/sqrt L).

## 5. Termo principal, caudas e conclusão

O modo zero e o truncamento físico são os das seções 2–3 da Etapa 43, inalterados. Em particular o produto de Euler dá exatamente 2H. Os erros de modo zero são menores que H vezes qualquer potência negativa de log n, exceto as restaurações explicitamente limitadas por O(H(log n)^2 (1+log M)/T) e O(H/T). A cauda física é O(H(log n)^(-15/2)+n^(5/6)(log n)^(65/2)), pelas contagens de quadrados e Shiu. Para absorvê-las na nova escala, observe uniformemente para Q admissível que rho(Q)>>1/L: separe p<=log n, use Mertens; os p maiores têm soma de recíprocos <=log Q/((log n) log log n)=o(1). Logo todos esses erros, bem como as novas caudas da seção 3, são o(H rho(Q)/sqrt L). Isto demonstra a proposição relativa à expansão das Etapas 42–43, sem hipótese RH.

Ferramentas externas conferidas: Bergelson et al., A generalization of Kátai's orthogonality criterion with applications, DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108 (artigo de pesquisa, o argumento ponderado acima é derivado, não citado como enunciado deles); Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf (página conferida visualmente); Mertens, 1874, fórmula de recíprocos e produto, exposição histórica de Lagarias e registro do volume 78, https://geodesic.mathdoc.fr/item/JRAM_1874__78/ . Entradas anteriores sobre Mertens para mu e Shiu são mantidas das Etapas 42–43. Nenhuma afirmação de originalidade.

## 6. Consequência e limite real

Para z=floor((log n)^(1/5)) (ou (log n)^(1/4)/2 pelo PNT), rho(Q_z) asymp 1/L. A fronteira deixa de ser exp(o(L^(1/3))) e passa a uma potência de log n. Subtrair F_1-F_{Q_z} elimina em soma assinada a contribuição dos compostos quadrado-livres de paridade par que têm fator <=z, com erro O(H/sqrt L). Não é uma estimativa da soma absoluta. Em eventual lacuna, a soma assinada restante é F_{Q_z}=2H+O(H/L^(3/2)), pois a projeção ímpar dos quadrado-livres é exatamente a massa dos primos. Não se obteve limsup E/H<2.

A barreira de J foi removida, mas o orçamento de correlações de Poisson ainda exige denominadores n^o(1). Ampliar um primorial Q_z até z=n^c tornaria log Q_z da ordem n^c, muito além desta prova. Para chegar a fatores de tamanho n^c será necessário mudar a implementação do crivo (pesos truncados, Buchstab, distribuição bilinear) com controle do erro ASSINADO; não basta prolongar esta expansão completa. É uma decisão de método, não solução de Legendre. RH também permanece em aberto. Revisão independente, certificação Lean, prioridade e limiar efetivo pendentes.

## 7. Execução efetiva

O corpo da função run de signed_rational_energy_test.js foi executado no ambiente V8 antes de publicar; a representação textual dessa mesma função é a fonte publicada. Não se alega execução separada em Node. Testes exatos em BigInt (com denominadores comuns): 5/5 grupos aprovados; 28 configurações de fatoração, 558 denominadores conferidos; 28 configurações de energia; 12 cortes racionais, 136 frequências verificadas; um contramodelo do corte absoluto em h; 12 verificações da identidade de variância restrita. As identidades são finitas, não certificam a prova assintótica. A tabela abaixo de produtos finitos usa ponto flutuante; não é uma amostra de janelas de primos.

|z|J(Q_z)|B(Q_z)|rho(Q_z)|
|---:|---:|---:|---:|
|2|2.50000000|0.75000000|0.50000000|
|7|11.42857143|0.43000000|0.22857143|
|23|27.56764033|0.31522672|0.16358820|
|97|66.67759521|0.23342098|0.12031729|
|257|115.41394860|0.19417398|0.09996282|
|997|216.61782273|0.15734380|0.08096526|

Sem merge, PR, build remoto ou gasto externo solicitado. Commit com [skip ci] para evitar CI de push. A publicação e a correspondência textual dos arquivos serão verificadas por leitura.
