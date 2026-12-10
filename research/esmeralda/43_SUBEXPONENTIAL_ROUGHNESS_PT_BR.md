# Etapa 43 — Uniformidade subexponencial do módulo e fronteira de rugosidade

10/12/2026. Base e0b39d8a978aa8b6887c6fd72614b4f0a0b799c2, Etapa 42. Extensão analítica em texto, incondicional, sujeita a revisão independente. Não é prova de Legendre ou RH, nem alegação de originalidade. A mudança é no orçamento de parâmetros: o módulo não precisa ser polilogarítmico. A estimativa de energia da Etapa 42 preserva a dependência em J(Q) mesmo em uma faixa subexponencial.

## 1. Enunciado

Mantenha X=n², H=2n+1, W_n(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, L=log log n, e A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²). Ponha

    F_Q(n)=sum_{(t,Q)=1} mu²(t) W_n(t) A(t),
    J(Q)=prod_{p|Q}(1+3/p).

Proposição: com constante absoluta e kernel fixado, uniformemente para

    1<=Q<=exp((log n)^(1/4)),

vale

    F_Q(n)=2H+O(H sqrt(J(Q)/L)).

Este enunciado não implica erro o(H) para todos os Q da nova faixa. O corolário útil é para primoriais Q_z=prod_{p<=z}p, com log z=o(L^(1/3)). Por exemplo, z=floor(exp(L^(1/4))) dá erro O(H L^(-1/8)); z=floor(exp(L^(1/3)/log L)) dá O(H/(log L)^(3/2)). Os cortes são assintóticos, não limiares efetivos. Em ambos os casos há cancelamento assinado na escala H dos compostos livres de quadrados de paridade par com algum primo <=z. Isso amplia a fronteira da Etapa 42, z=floor(L/2), mas não a torna uma potência positiva de n.

## 2. Expansão e caudas físicas

A expansão exata da Etapa 42 é válida para todo Q, pois mu²(dm)lambda(d)=mu(d)mu²(m)1_{(d,m)=1}. Expanda gcd(d,m)=1 em k|d,m, escreva d=k u,m=k v, e depois expanda mu²(v) em a²|v. Só k,a livres de quadrados contribuem; M=kQ, (k,Q)=1, e a,u,v devem ser coprimos com M. Expanda a coprimalidade da variável j=v/a² por e|rad(M), b=a²e. O resultado para cada k,a,e, com pesos mu(a)mu(e), é uma soma externa em u<=U=n/k de f_M(u)=mu(u)1_{(u,M)=1} multiplicada pela soma interna em i, t=k²bui, peso W_n(t)log(t/(k²u²)). Não sobra fator mu(k), pois mu(ku)mu(k)=mu(u)1_{(k,u)=1}.

Trunque k,a<=T=floor((log n)^80) antes de expandir em e. A cauda é a mesma da Etapa 42, independente de Q: cada inteiro afetado tem divisor quadrado s² com s>T, e o número desses inteiros é O(H/T+n^(2/3)). Por inteiro, a soma de módulos da expansão em d,k,a é <=||w|| log((n+1)²) tau(t)^3. Shiu para tau^6 (módulo 1, H>=X^(1/3), tau(p^j)^6<=64^j, tau(t)^6<<_eps t^eps) e Cauchy-Schwarz dão

    O(H(log n)^(-15/2)+n^(5/6)(log n)^(65/2))=o(H/sqrt L).

Não se precisa de Shiu em progressões de módulo crescente. A demonstração da contagem de quadrados e a referência de Shiu estão na Etapa 42.

## 3. Modo zero com módulo grande

Escreva Y0=H/k², Z0=X/k². A frequência zero de Poisson tem fator H/k² e densidade interna (restaurando a>T)

    delta(M)=sum_{(a,M)=1}mu(a)/a² * sum_{e|rad(M)}mu(e)/e
            = zeta(2)^(-1) prod_{p|M} p/(p+1).

O erro de restauração é <= O(H(log n)^2 (1+log M)/T), usando a cota trivial da soma harmônica ponderada pelo logaritmo em u, sum_{e|rad(M)}1/e<=1+log M, sum k^-2 convergente e sum_{a>T}a^-2<=1/T. Uniformemente log M<=2(log n)^(1/4) para n grande. Logo este erro é o(H/sqrt L).

A série de f_M é 1/zeta(s) prod_{p|M}(1-p^-s)^-1. Para justificar a derivada e a truncagem em U, escreva f_M=mu*1_smooth(M), onde 1_smooth(M)(r) indica que todo fator primo de r divide M (r=1 incluído). Para y>=U/2, divida r<=sqrt y e r>sqrt y. A cota clássica de Mertens Mert(y)<< y exp(-c sqrt(log y)), aplicada ao primeiro trecho, e a soma de 1/r no segundo fornecem

    |sum_{u<=y} f_M(u)|
      << y M exp(-c' sqrt(log y)) + y^(3/4) M².

Aqui sum_{r smooth}1/r<=M, e sum_{r smooth,r>sqrt y}1/r <= y^-1/4 prod_{p|M}(1-p^-1/2)^-1<=y^-1/4 M². A última desigualdade vale localmente (1-p^-1/2)^-1<=p², inclusive p=2. Temos U>=n/T, log M<=2(log n)^(1/4)=o(sqrt(log U)). Assim, para TODOS y>=U/2, a cota acima é << y exp(-c'' sqrt(log y)), com c''>0 absoluta e n suficientemente grande. Por soma parcial, as caudas em U das séries sum f_M(u)/u e sum f_M(u)log u/u são O_A((log n)^-A) para qualquer A fixo, uniformemente. A anulação e a derivada no ponto 1 são 0 e M/phi(M), respectivamente. Portanto o modo zero por k é

    2Y0 delta(M) M/phi(M) + O_A(Y0(log n)^-A),

além da restauração de a já estimada. Somar k e restaurar k>T custa O(H/T), pois delta(M) M/phi(M)=zeta(2)^-1 prod_{p|M}(1-p^-2)^-1<=1. O produto de Euler da Etapa 42 mostra que a soma principal é 2H para cada Q, sem depender do tamanho de Q. Nenhuma troca de limite com Q fixo é usada para o erro uniforme.

Fonte conferida nesta rodada: Nicol Leong et al., On some effective results involving zeros of the Riemann zeta function, https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/on-some-effective-results-involving-zeros-of-the-riemann-zeta-function/8D885EAF542CEA62250CDF37719DC7B0 , trecho sobre a soma de Möbius. Usamos apenas o limite clássico com raiz quadrada de log y, não RH.

## 4. Novo orçamento subexponencial

Defina V=exp((log n)^(1/3)). Para n suficientemente grande, T<=V, M<=V, e<=V, b=a²e<=V³, k²b<=V^5; o número total de escolhas k,a,e é <=V³. Todos esses fatores são n^o(1), mas NÃO são necessariamente polilogarítmicos. Para cada k,a,e, Poisson em i dá amplitudes

    c_{b,h}(u)=Y0/(bu) ghat_u(hY0/(bu)),
    g_u(v)=w(v)log((X+Hv)/(k²u²)),
    fase e(-hZ0/(bu)),

com e(x)=exp(2pi i x) na fórmula de fase (não confundir com o divisor e). As cotas de Fourier e variação total da Etapa 42 continuam uniformes: H/X=O(1/n) independente dos parâmetros; para u~R, x=R/Y0, L_R=1+|log(U/R)|,

    sup|c_{b,h}|+var(c_{b,h}) << L_R/(b x) (1+|h|/(b x))^-2.

Para u<=n/V^12, a cota absoluta dos modos não nulos por u e por denominador é O((ub/Y0)(1+log(U/u))). Usando Y0>=n/V², log n<=V, e sum_{u<=n/V^12}u<<n²/V^24, o total sobre todos k,a,e é O(n V^(-15)). Se U for menor que o corte, a mesma cota se aplica a toda a soma. Para |h|>K=floor(V^12), a cota por denominador após somar u<=U é O(U² b/(Y0 K))=O(n b/K), e o total é O(n V^(-6)). Ambas são o(H/sqrt L). Não se estende a antiga cota com K polilogarítmico, que seria insuficiente neste novo regime.

Nos blocos restantes n/(2V^12)<=R<=n, temos R=n^(1+o(1)), Z0=n^(2+o(1)), Y0=n^(1+o(1)), b,K=n^o(1), uniformemente. A energia diagonal das frequências racionais h/b calculada na Etapa 42 não depende da faixa de Q, e é

    V_R = L_R² (Y0/R) J(M).

Relembrando: as frequências comuns não nulas de b,c são j/gcd(b,c), e a soma dos produtos de amplitudes por par de denominadores é << L_R²/(x lcm(b,c)). A soma de 1/lcm(a²e,a'²e') é <=zeta(2)^3 J(M), pois a,a' são coprimos com M e e,e' dividem rad(M). Os quatro estados locais nos pares e,e' dão 1+3/p. Logo o custo J não cresce com o número bruto de denominadores.

## 5. Dilatações primas e correlações

Escolha P=floor(n^(1/16)), os primos K<p<=P, S=sum 1/p. Atenção: agora log log K=(1/3)L+log 12+o(1), portanto Mertens dá

    S=(2/3)L+O(1),

não S~L. A comparação S asymp L, que é o necessário, continua válida. Fonte consultada: Mertens, fórmula para soma de recíprocos, https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html , Teorema 6.3.1; critério de Kátai em Bergelson et al., DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108 .

Denote por z(u) a soma truncada de modos não nulos em a,e,h, restrita a um subintervalo do bloco. A expansão de z(pm) conj(z(qm)) contém fases -Z0(h/(bp)-j/(cq))/m. Com p!=q, p,q>K>=|h|,|j| e p,q>b,c, nenhuma ressonância é possível: h c q=j b p forçaria p|hc. Quando p=q, as ressonâncias são exatamente h/b=j/c. Para p=q=1 isso também descreve a energia não dilatada. O suporte comum implica m~R/p e p/q em [1/2,2]. Com N=|hcq-jbp|>=1, a segunda derivada tem módulo comparável a Z0 N p/(bc R³). Pelo teste de segunda derivada de van der Corput (referência e enunciado na Etapa 42), cada soma não ressonante é

    O(sqrt(Z0 N/(bc p R)) + sqrt(bc R³/(Z0 N p)))=O(n^(1/2+o(1))),

pois N<=3K max(b,c)p. O número de pares de modos, os supremos e as variações de amplitudes são V^O(1) (o fator log n também é <=V); portanto n^o(1), sem potência oculta de P. A soma parcial preserva a ordem n^(1/2+o(1)) uniformemente em p,q,k,R,Q. Com a energia diagonal da seção 4,

    sum_u |z(u)|² << R V_R+O(n^(1/2+o(1))),
    sum_m |z(pm)|² << (R/p)V_R+O(n^(1/2+o(1))),
    |sum_m z(pm) conj(z(qm))| << n^(1/2+o(1)), p!=q.

Em toda a faixa R V_R>=Y0>=n^(1-o(1)). Assim P² n^(1/2+o(1))=n^(5/8+o(1)) é absorvido, inclusive após somar todos os pares de dilatações. O erro de variância da contagem omega_P(u) dos primos escolhidos é O(P²+PS), também absorvido por RS. A prova ponderada de Kátai da Etapa 42 pode agora ser reutilizada com estes novos parâmetros: inserir omega_P por Cauchy-Schwarz custa O(R sqrt(S V_R)); a falha de multiplicatividade completa de f_M só em p|m custa, por Cauchy-Schwarz sobre os pares (p,m),

    2 sqrt(2R sum_p p^-2) sqrt(sum_p sum_m |z(pm)|²)
       << R sqrt(S V_R).

A norma quadrática da soma sobre p é O(R S V_R) pela diagonal e pelo controle das correlações. A aplicação final de Cauchy-Schwarz em m<=2R e a divisão por S dão

    |sum_u f_M(u)z(u)| << R sqrt(V_R/L).

Nenhuma hipótese nova sobre a distribuição de Möbius em intervalos curtos foi usada. A dependência uniforme do novo intervalo de Q foi verificada por V^O(1), não pressuposta a partir da versão polilogarítmica.

Somar os blocos custa O(sqrt(U Y0 J(M)/L)), pois sum_R sqrt(R)(1+log(U/R))<<sqrt U. Somar k<=T custa O(H sqrt(J(Q)/L)), por J(kQ)<=J(k)J(Q) e sum_{k squarefree} sqrt(J(k))/k^(3/2)<infinito. Com as duas caudas dos modos, a cauda física e o modo zero, resulta a proposição.

## 6. Fronteira e limitação

Para Q_z=prod_{p<=z}p, z=floor(exp(L^(1/4))) ou floor(exp(L^(1/3)/log L)), o PNT (ou a cota trivial log Q_z<=z log z) dá log Q_z<= (log n)^(1/4) para n grande, pois log z=o(L). Pelo segundo teorema de Mertens,

    log J(Q_z) <= 3 sum_{p<=z}1/p = 3 log log z+O(1),
    J(Q_z)<< (log z)^3.

Logo o erro relativo é O((log z)^(3/2)/sqrt L), ou L^(-1/8) na primeira escolha e (log L)^(-3/2) na segunda. Mais geralmente a condição log z=o(L^(1/3)) torna o erro o(1). Para t livre de quadrados, a projeção ímpar de A(t) é log t se t primo, zero caso contrário, pela Etapa 35. Todos os primos da janela superam z. Portanto subtrair F_1 e F_{Q_z} elimina, em soma assinada e pontual, o setor livre de quadrados de paridade par com algum fator <=z. Comparar com a inversão da Etapa 40 mantém a remoção dos não livres de quadrados na escala H, como na Etapa 42.

Em qualquer eventual lacuna, o resíduo dos compostos pares livres de quadrados, todos os fatores >z, continua igual a 2H+o(H). Não se demonstrou sua cota superior estritamente menor que 2H. Não há controle de módulos da ordem n^c, nem de primos excluídos até n^c. A expansão direta esbarra na exigência de parâmetros n^o(1) e o custo J(Q_z)~constante*(log z)^3 (a ordem inferior também segue de Mertens e sum_p p^-2<infinito) ultrapassa L quando log z>>L^(1/3). Aumentar o alcance em Q sozinho já não elimina essa barreira de energia. Para obter uma fronteira de tamanho n^c, seria necessário outro método ou economia bem maior no argumento multiplicativo, não simplesmente aumentar K e V. A próxima investigação deve buscar aproveitar sinais na energia em vez de majorar todos os produtos por seus módulos, ou aplicar uma decomposição alternativa do resíduo.

## 7. Execução efetiva

O corpo da função run de subexponential_roughness_test.js foi executado em ambiente V8 nesta rodada e é publicado exatamente a partir de sua representação textual. Não se alega execução separada de Node. Grupos aprovados: 6/6. A expansão exata (t<=2500, Q até 510510), convolução de mu restrita (t<=1000, M até 9699690), frequências comuns e ausência de ressonância, orçamento simbólico de expoentes, produtos locais (BigInt) e fatoração segmentada são testados separadamente. Os pesos aditivos inteiros substituem logaritmos no teste de expansão. Os experimentos abaixo usam logaritmos e pesos em ponto flutuante; não certificam a assíntota, o teorema de Shiu, Mertens ou Van der Corput. Quatro janelas, 87040 inteiros segmentados, 20 configurações. Os cortes z são ilustrativos, NÃO correspondem à escala do regime assintótico. Para vários z, Q_z excede em muito a faixa provada para os n experimentais; não se alega que a estimativa já se aplique numericamente ali.

|n|z|livres de quadrados retidos|F_Q/H|par/H|primos/H|
|---:|---:|---:|---:|---:|---:|
|512|1|626|2.022296534|1.042310119|0.979986415|
|512|7|229|1.842624697|0.862638282|0.979986415|
|512|23|167|1.686901633|0.706915218|0.979986415|
|512|97|121|1.39617551|0.416189095|0.979986415|
|512|257|100|1.17425489|0.194268475|0.979986415|
|2048|1|2495|1.987024881|0.999449403|0.987575479|
|2048|7|911|1.975177194|0.987601715|0.987575479|
|2048|23|669|1.850590342|0.863014864|0.987575479|
|2048|97|492|1.637482377|0.649906898|0.987575479|
|2048|257|416|1.473014855|0.485439376|0.987575479|
|8192|1|9948|2.006230001|1.064161974|0.942068028|
|8192|7|3630|1.992961969|1.050893941|0.942068028|
|8192|23|2658|1.933455804|0.991387776|0.942068028|
|8192|97|1976|1.778986141|0.836918113|0.942068028|
|8192|257|1632|1.624435382|0.682367355|0.942068028|
|32768|1|39846|1.995933779|1.005347062|0.990586717|
|32768|7|14532|1.989748001|0.999161284|0.990586717|
|32768|23|10635|1.963163179|0.972576463|0.990586717|
|32768|97|7882|1.866597099|0.876010382|0.990586717|
|32768|257|6546|1.751708482|0.761121765|0.990586717|

O hash será conferido via leitura após publicação; não se reivindica hash de arquivo local não calculado. Main e prova upstream preservadas; sem merge, PR, build remoto ou gasto externo iniciado. Revisão independente, formalização Lean, originalidade e limiar efetivo pendentes. Legendre permanece em aberto.
