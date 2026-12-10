# Etapa 42 — Restrição a livres de quadrados e energia conjunta das frequências racionais

10/12/2026. Base 091d2a3dc5b609b3870e0d26094b636df05ae338, Etapa 41. Proposição analítica em texto, incondicional, sujeita a revisão independente. Sem alegação de originalidade ou solução de Legendre/RH.

## 1. Resultado

Se X=n², H=2n+1, W_n(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1] e zero fora, L=log log n, e A(t), C(t) são os coeficientes da Etapa 40, ponha

    F_Q(n)=sum_{(t,Q)=1} mu²(t) W_n(t) C(t).
    J(Q)=prod_{p|Q}(1+3/p).

Afirmamos uniformemente para 1<=Q<=log n,

    F_Q(n)=2H+O(H sqrt(J(Q)/L)).

Aqui C=A quando t é livre de quadrados. Em particular, J(Q)<< (1+log L)^3 uniformemente nessa faixa, logo F_Q(n)=2H+o(H) para TODOS os Q admissíveis. O ganho em relação à Etapa 41 é que restringimos a soma a livres de quadrados, e o custo do módulo na estimativa é muito menor. A soma é assinada.

## 2. Expansão e truncamento

Para t=dm na janela aberta, d<=n<m. Então mu²(t) lambda(d)=mu(d)mu²(m)1_{(d,m)=1}. Expanda esta última indicadora por sum_{k|d,m} mu(k), escreva d=k u, m=k v. Só k livres de quadrados contribuem; mu(d)mu(k)=mu(u)1_{(k,u)=1}, e mu²(kv)=mu²(v)1_{(k,v)=1}. Com M=kQ e (k,Q)=1,

    F_Q=sum_{k squarefree,(k,Q)=1} sum_{u<=n/k,(u,M)=1} mu(u)
       sum_{v,(v,M)=1} mu²(v) W_n(k²uv) log(v/u).

A expansão mu²(v)=sum_{a²|v}mu(a), v=a² j, exige (a,M)=1. Expanda a coprimalidade de j por e|rad(M), j=e i. Cada termo tem peso mu(a)mu(e) e denominador b=a² e; a variável física é t=k²bui. O logaritmo é log(t/(k²u²)), com o corte exterior U=n/k.

Ponha T=floor((log n)^80). Trunque k e a em T ANTES da expansão em e. A cauda original é suportada em t divisível por algum quadrado s², s>T (pois k² e a² dividem t). O número desses inteiros é O(H/T+n^(2/3)): até s=n^(2/3) conte múltiplos, acima desse valor fixe o cofator e use que o intervalo de s entre n/sqrt(m) e (n+1)/sqrt(m) tem comprimento <=1. A contribuição absoluta por t da expansão em d,k,a é <=||w|| log((n+1)²) tau(t)^3. Shiu para tau^6 dá sum_{X<t<(n+1)²} tau(t)^6 << H(log n)^63, pois tau(p^j)^6<=64^j, tau(t)^6<<_eps t^eps, e H>=X^(1/3). Cauchy-Schwarz dá erro

    O(H(log n)^(-15/2)+n^(5/6)(log n)^(65/2))=o(H/sqrt L).

Nenhuma restrição de Q é necessária nesta cota de cauda.

## 3. Modos zero

Fixe k<=T, M=kQ<= (log n)^81, Y0=H/k², Z0=X/k², U=n/k. Poisson em i dá, para cada b=a²e,

    sum_h (Y0/(bu)) ghat_u(hY0/(bu)) exp(-2pi i h Z0/(bu)),
    g_u(v)=w(v) log((X+Hv)/(k²u²)).

A soma exterior é com f(u)=mu(u)1_{(u,M)=1}. A densidade do v interno depois da expansão completa é

    delta(M)=sum_{(a,M)=1} mu(a)/a² * sum_{e|rad M}mu(e)/e
            = (1/zeta(2)) prod_{p|M} p/(p+1).

Restaurar a soma em a>T apenas no modo zero custa O(H (log n)^2 (1+L)/T), pela cota trivial harmônica em u, sum_{e|rad M}1/e<=1+log M e sum k^-2<infinito.

A série de f é F_M(s)=1/zeta(s) prod_{p|M}(1-p^-s)^-1. Para justificar derivar em s=1 e truncar em U uniformemente, use f=mu*1_{P^+(r)|M}, onde a notação significa que TODOS os fatores primos de r dividem M (inclui r=1). Para y>=U/2, divida a convolução em r<=sqrt y e r>sqrt y. No primeiro trecho a estimativa clássica de Mertens para mu dá O(y M exp(-c sqrt(log y))), já que sum_r 1/r=prod_{p|M}(1-1/p)^-1<=M. No segundo, use sum_{r>sqrt y}1/r<= y^-1/4 prod_{p|M}(1-p^-1/2)^-1<=y^-1/4 M². Logo a soma acumulada de f tem decaimento suficiente para todas as caudas logarítmicas, uniformemente para M<=log^81 n e U>=n/log^80 n. Assim F_M(1)=0, F'_M(1)=M/phi(M), e o modo zero por k é 2Y0 delta(M) M/phi(M)+O_A(Y0(log n)^-A), além do erro de truncamento já controlado. Usamos integral w=1 e J=integral w log((X+Hv)/k²)=2log U+O(1/n).

O produto delta(M) M/phi(M)=zeta(2)^-1 prod_{p|M}(1-p^-2)^-1. Restaurar k>T neste termo custa O(H/T), pois o produto <=zeta(2). Somando sobre k livres de quadrados coprimos com Q, a identidade de Euler

    (1/zeta(2)) prod_{p|Q}(1-p^-2)^-1
       * prod_{p not dividing Q}(1+1/(p²-1))=1

mostra que o termo principal é exatamente 2H.

## 4. Energia conjunta: não somar separadamente os quadrados a²

Fixe k e um bloco u~R<=U, escreva x=R/Y0, L_R=1+|log(U/R)|. Para b=a²e, a<=T, (a,M)=1, e|rad(M), a amplitude do modo h é c_{b,h}(u)=Y0/(bu) ghat_u(hY0/(bu)), com o sinal mu(a)mu(e). Três integrações por partes (w,w' nulos nas fronteiras) e diferenciação em u dão

    sup |c_{b,h}|+var(c_{b,h}) << L_R/(b x) (1+|h|/(b x))^-2.

O parâmetro físico H/X=O(1/n) é independente de k,b. A variação é no bloco, também em intervalos parciais. A energia diagonal das frequências h/b deve ser calculada em conjunto. Para dois denominadores b,c, as frequências comuns não nulas são j/gcd(b,c), j inteiro não nulo. Portanto, majorando os produtos de amplitudes por seus supremos, a contribuição diagonal por par de denominadores é

    << L_R²/(bc x²) sum_{j!=0}(1+|j|/(gcd(b,c)x))^-4
    << L_R²/x * 1/lcm(b,c).

A última soma é <=2 gcd(b,c)x/3 por comparação com a integral de função decrescente. Como os fatores de a,a' são coprimos com M, enquanto e,e' dividem rad(M),

    sum_{a,a',e,e'} 1/lcm(a²e,a'²e')
      <= (sum_{a,a'>=1}1/lcm(a,a')²) * prod_{p|M}(1+3/p)
      <= zeta(2)^3 J(M).

Para a primeira soma escreva a=g i, a'=g j, (i,j)=1 e retire a condição de coprimalidade. Para a segunda há quatro escolhas locais (nenhum, só e, só e', ambos), com pesos 1,1/p,1/p,1/p. Esta convergência é o ganho: estimar cada a isoladamente e somar a economia 1/a perderia um fator log T. Defina V_R=L_R² Y0/R J(M). A energia das frequências agrupadas é O(V_R), incluindo quaisquer truncamentos.

## 5. Controle uniforme de correlações e aplicação de Kátai

Detalhamos os parâmetros para não invocar uniformidade não demonstrada. Temos b<=log^241 n, k²b<=log^401 n. Para u<=n/log^500 n, os modos não nulos custam, por denominador, O((u b/Y0)(1+log(U/u))) por u, por duas integrações por partes. Somando u e depois todos os k,a,e (no máximo log^241 n escolhas), o erro é O(n/log^350 n). Para todos os u<=U, a cauda |h|>K=floor(log^600 n) custa O(U² b/(Y0 K))=O(n b/K) por denominador, logo O(n/log^118 n) no total. Assim os blocos restantes têm R=n^(1+o(1)), e b,K,k e seus inversos, quando relevantes, são polilogarítmicos.

Escolha primos K<p<=P=floor(n^(1/16)), S=sum 1/p~L. Denote por z(u) a soma de modos não nulos truncados, conjunta em a,e,h, com suporte num subintervalo do bloco. Na correlação z(pm) conj(z(qm)) o suporte comum implica p/q em [1/2,2], m~R/p. A fase é

    -Z0(h/(bp)-j/(cq))/m.

Para p!=q, não há ressonância: h c q=j b p implicaria p|h c, impossível porque p>K>=|h| e c<p. Para p=q, as ressonâncias são exatamente h/b=j/c; para a energia não dilatada use p=q=1. Em qualquer caso não ressonante, N=|h c q-j b p| é inteiro >=1 e <=O(K max(b,c)p). A segunda derivada tem módulo comparável a Z0 N p/(bc R³). Van der Corput dá

    O(sqrt(Z0 N/(bc p R)) + sqrt(bc R³/(Z0 N p)))=O(n^(1/2+o(1))).

As amplitudes e suas variações, e o número de termos em a,e,h, são polilogarítmicos; soma parcial e soma sobre todos os pares preservam n^(1/2+o(1)) uniformemente em p,q,k,R,Q (não se esconde potência de P em n^o(1)). A diagonal é controlada pela seção 4. Conclui-se

    sum_u |z(u)|² << R V_R+O(n^(1/2+o(1))),
    sum_m |z(pm)|² << (R/p)V_R+O(n^(1/2+o(1))),
    |sum_m z(pm) conj(z(qm))| << n^(1/2+o(1)) para p!=q.

O termo R V_R=Y0 L_R² J(M)>=n^(1-o(1)). A contagem de múltiplos dá variação quadrática sum_{u<=2R}(omega_P(u)-S)²=O(R S+P²+PS)=O(R S). Cauchy-Schwarz produz erro O(R sqrt(S V_R)) ao inserir omega_P no somatório. Para f=mu(u)1_{(u,M)=1}, multiplicatividade vale quando p não divide m; diferentemente de lambda, NÃO é completa. O erro ao substituir f(pm) por f(p)f(m) é limitado por

    2 sum_p sum_{m:p|m}|z(pm)|
      <= 2 sqrt(2R sum_p p^-2) * sqrt(sum_p sum_m |z(pm)|²)
      << R sqrt(S V_R).

A contagem usada é floor(2R/p²), sem arredondamento para cima. Aplicando Cauchy-Schwarz em m à soma principal e expandindo os pares p,q, a norma ao quadrado é O(R S V_R+P² n^(1/2+o(1)))=O(R S V_R). Dividindo por S resulta

    |sum_u f(u) z(u)| << R sqrt(V_R/L).

Somar blocos diádicos custa O(sqrt(U Y0 J(M)/L)), porque sum_R sqrt(R)(1+log(U/R))<<sqrt U. Somar k<=T custa O(H sqrt(J(Q)/L)), usando J(kQ)<=J(k)J(Q) e sum_{k squarefree} sqrt(J(k))/k^(3/2)<infinito por produto de Euler. Com as caudas e o modo zero, conclui-se a proposição.

Fontes consultadas: Bergelson et al., critério de Kátai, DOI 10.3934/dcds.2019108 (https://www.aimsciences.org/article/doi/10.3934/dcds.2019108); Graham e Kolesnik, Theorem 2.2, p.8 (https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf); Nair e Tenenbaum, Acta Math. 180, p.119, enunciado de Shiu (https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf). As duas páginas PDF foram verificadas visualmente. Mertens clássico é a entrada da Etapa 34. A prova triangular e a energia racional acima são derivadas aqui, não atribuídas aos autores como seus enunciados.

## 6. Consequências e obstáculo

Para Q<=log n, separe p|Q em p<=L² e p>L². Por Mertens, sum_{p<=L²}1/p=log log(L²)+O(1), e os maiores contribuem <=log Q/(L² log(L²))=o(1). Assim J(Q)<< (1+log L)^3. Em particular, para Q_z=prod_{p<=z}p, z=floor(L/2), PNT garante Q_z<=log n para n grande. Logo

    sum_{t squarefree, P^-(t)>z} W_n(t) A(t)=2H+O(H(1+log L)^(3/2)/sqrt L).

Para livres de quadrados, a projeção ímpar de A é log t somente para t primo, zero para outros inteiros. A parte par restante é, portanto, exatamente F_Q menos a massa de primos (todos os primos da janela são >Q, para Q<=log n). Subtrair Q=1 e Q_z prova cancelamento ASSINADO dos compostos livres de quadrados com algum primo <=z. Comparar F_1 com C_1^* da Etapa 40 prova cancelamento assinado de todos os não livres de quadrados na soma corrigida; a parte ímpar desses é apenas potências próprias ímpares e vale O(log n loglog n). Assim também o resíduo PAR não livre de quadrados é O(H/sqrt L). Isto é mais forte que simplesmente limitar contagens de fatores repetidos: dispensa sua contribuição assinada na escala H. Não autoriza descartar sua soma absoluta.

A nova redução é aos compostos livres de quadrados, com número par de fatores distintos, todos > (log log n)/2 (arredondado). Em eventual lacuna sua soma assinada deve ser 2H+o(H). O limiar continua 2; a cota superior estritamente inferior a 2 NÃO foi obtida. O método ainda não atinge z=n^c. Não há limiar efetivo, revisão independente, formalização Lean ou prioridade científica estabelecida. Legendre em aberto.

## 7. Execução efetiva

O corpo da função run do arquivo squarefree_joint_energy_test.js foi executado em V8 nesta rodada. Não se alega execução separada de Node. O mesmo corpo é publicado, com invocação de relatório no final. Foram aprovados 5/5 grupos: expansao exata por k,a,e; projecao livre de quadrados ate 4000; produto de Euler finito BigInt; frequencias comuns e nao ressonancia; energia e soma de mmc. Os testes de expansão, projeção, Euler (BigInt) e não ressonância usam aritmética inteira; a cota de energia e as somas do relatório usam ponto flutuante, sem certificação de limites assintóticos. Foram fatoradas por segmentos quatro janelas, 87040 inteiros, com quatro cortes ilustrativos em cada. A soma das partes livres de quadrados e repetidas usa C da Etapa 40, pesos normalizados por H. Os cortes finitos não representam o regime assintótico z=floor(L/2).

|n|z|livres de quadrados retidos|F_Q/H|repetidos C/H|primos/H|
|---:|---:|---:|---:|---:|---:|
|512|1|626|2.02229653|-0.05225814|0.97998642|
|512|7|229|1.84262470|-0.01638200|0.97998642|
|512|23|167|1.68690163|0.00000000|0.97998642|
|512|97|121|1.39617551|0.00000000|0.97998642|
|2048|1|2495|1.98702488|-0.00942583|0.98757548|
|2048|7|911|1.97517719|-0.01770574|0.98757548|
|2048|23|669|1.85059034|0.00000000|0.98757548|
|2048|97|492|1.63748238|0.00000000|0.98757548|
|8192|1|9948|2.00623000|-0.01306727|0.94206803|
|8192|7|3630|1.99296197|-0.01597656|0.94206803|
|8192|23|2658|1.93345580|-0.00379897|0.94206803|
|8192|97|1976|1.77898614|-0.00000000|0.94206803|
|32768|1|39846|1.99593378|0.00041616|0.99058672|
|32768|7|14532|1.98974800|-0.00568253|0.99058672|
|32768|23|10635|1.96316318|-0.00509466|0.99058672|
|32768|97|7882|1.86659710|-0.00002875|0.99058672|

Main e prova upstream preservadas; sem merge, PR, build remoto ou gasto externo iniciado.
