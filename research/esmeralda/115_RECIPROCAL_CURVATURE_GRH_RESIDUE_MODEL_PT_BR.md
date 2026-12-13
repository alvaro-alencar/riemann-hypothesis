# Etapa 115 — Curvatura recíproca localizada e contramodelo com suporte nos primos

13/12/2026. HEAD inicial confirmado 90683c4acc029f1d0b24bcf1f487eb754e85de29 (114); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 06, 34, 54, 113 e 114. Objetivo: determinar qual informação localizada deve ser extraída do mecanismo de Stepanov/Alpöge–Claude, evitando confundir uma desigualdade global com a diferença que mede primos numa única janela. Dois resultados: uma identidade e constantes suficientes explícitas, e uma obstrução mais forte que a da etapa 114. A identidade é determinística; o contramodelo usa GRH para garantir a oferta de primos na reparação de classes. Nenhuma prova de Legendre, nenhuma nova demonstração de RH ou GRH. Sem certificação Lean.

## 1. Identidade local: remover as componentes afins da cauda

Ponha X=n², Y=(n+1)², H=Y-X. Seja θ(t)=sum_{p<=t} log p e

    R(y)=-integral_y^infinito (θ(t)-t) dt/t²,
    F(u)=R(1/u).

A integral converge, por exemplo pela forma clássica do TNP com resto de região livre de zeros ou sob RH. A identidade local abaixo não precisa de hipótese sobre os zeros: basta uma primitiva local dessa mesma derivada. Seja l=1/Y, r=1/X, u0=(l+r)/2, h=(r-l)/2 e K(u)=(h-|u-u0|)_+. No sentido de distribuições, a mudança de variável tem sinal negativo:

    F'(u)=1/u-θ(1/u),
    F''(u)=-1/u²+sum_p log p δ_(1/p).

Cada salto de θ(1/u) ao crescer u é PARA BAIXO, logo o átomo em F'' é positivo. Defina Δ²F=F(l)-2F(u0)+F(r). Integração contra a tenda K (ou integração por partes duas vezes) dá exatamente

    Δ²F + D_n = sum_{X<p<Y} log p K(1/p),
    D_n=log(u0²/(lr))
        =log((X+Y)²/(4XY))
        =log(1+H²/(4XY)) > 0.                              (1)

Os extremos têm peso zero; não há dúvida de convenção nos saltos. A tenda é estritamente positiva no interior. Em particular, uma janela vazia é EQUIVALENTE a Δ²F=-D_n. Como n² D_n ->1, uma condição suficiente é limsup n²(-Δ²F)<1. Não se conclui essa condição da fórmula explícita ordinária.

Defina E_n(F)=inf_{a,b reais} sup_{u em [l,r]} |F(u)-a-bu|. A segunda diferença anula qualquer função afim, então |Δ²F|<=4 E_n(F). Assim

    limsup_{n->infinito} n² E_n(F)<1/4                       (2)

é suficiente para Legendre assintótica. Se a janela é vazia, F=log u+função afim em seu interior, por F''=-1/u². A cota inferior E_n(F)>=D_n/4 é assintoticamente afiada: a distância vertical da concavidade de log u à sua secante está entre 0 e (r-l)²/(8 l²), pela cota |(log u)''|<=1/l². Transladar a secante para cima por metade desse máximo dá erro <=(r-l)²/(16 l²). Multiplicar por n² e comparar com D_n/4 mostra n² E_n(F)->1/4 ao longo de qualquer sequência de lacunas. Isto é uma obstrução exata à escala e não apenas uma comparação de ordens vagamente necessárias.

## 2. O kernel original e uma margem quantitativa suficiente

Seja w(v)=30 v²(1-v)² em [0,1], zero fora; integral w=1. Escreva W_n(t)=w((t-X)/H) e g_n(u)=W_n(1/u). Tanto g quanto g' se anulam nos extremos. Logo, por integração por partes,

    S(n)-H = integral_l^r F(u) g_n''(u) du,
    S(n)=sum_p log p W_n(p).                                (3)

A contribuição do termo contínuo é integral g_n(u)/u² du = integral_X^Y W_n(t)dt=H. As componentes afins não contribuem para o lado direito. A desigualdade de dualidade L∞-L1 dá |S(n)-H|<=E_n(F) I_n, I_n=integral |g_n''|. Derivação, com t=1/u:

    g_n''(u)= 2t³ w'(v)/H + t⁴ w''(v)/H²,
    I_n=integral_0^1 |2t w'(v)+(t²/H)w''(v)| dv, t=X+Hv.

O limite segue por comparação uniforme do coeficiente: I_n=(X²/H)(integral |w''|+O(1/n)). Aqui w'=60v(1-v)(1-2v) tem extremos +/-10/sqrt(3) e zeros nas duas fronteiras e no meio. Assim integral |w''|=40/sqrt(3), e

    H/I_n ~ (sqrt(3)/10)n^(-2).

Portanto, se limsup n² E_n(F)<=κ<sqrt(3)/10, então

    liminf S(n)/H >= 1-(10/sqrt(3))κ > 0.                   (4)

Isso daria uma margem positiva, não somente presença de um primo. Aplicando adicionalmente a redução assinada da Etapa 65, F_{1,Q}=S+E_Q^sf=2H+o(H) na faixa ali demonstrada (nenhum primo da janela divide Q), (4) daria limsup E_Q^sf/H<=1+(10/sqrt(3))κ<2. Não revalidamos o lema analítico da 65 nesta rodada; não usamos essa redução para provar (1)-(4). Também não afirmamos (2) ou a hipótese de (4) para os primos reais. O objetivo é tornar preciso um alvo para a técnica automórfica.

## 3. Ligação exata com a cauda de Alpöge–Claude

No guia de Rubinstein v1.5.15 (11/12/2026), eqs. (2.3),(2.8),(2.9), a medida positiva tem pesos ν(m)=Λ(m)(1-χ_d(m))1_{m≡1 mod Q}, Q=18480, d fixado como ali. O termo principal da contagem acumulada é αt, α=1/φ(Q). A cauda é R_d(y)=-integral_y^infinito (Ψ_d(t)-αt)dt/t², relacionada à soma de rampas sum_{m<=y}ν(m)(1/m-1/y). A construção por theta lifts fornece uma desigualdade unilateral GLOBAL R_d(y)<=y^(-1/2+ε). Não se inferem limites de uma segunda diferença subtraindo desigualdades superiores independentes: o termo central tem sinal negativo.

O mesmo cálculo determinístico das seções 1-2 vale para F_d(u)=R_d(1/u), trocando D_n e H por αD_n e αH e θ por Ψ_d. Se, para um d fixo admissível, limsup n² E_n(F_d)<α/4, a soma ponderada pela tenda é >=c D_n, c>0. Se usarmos o limiar α sqrt(3)/10, a soma pelo kernel quártico é >=cH. Nos dois casos existe um PRIMO na janela: os pesos de potências próprias são <=2 log m; nenhuma potência de expoente par cai no intervalo aberto entre quadrados, e para cada expoente ímpar >=3 a raiz correspondente percorre um intervalo de comprimento <1, logo a massa total de potências próprias é O(log² n). Com a tenda seu peso adicional é no máximo h=O(n^-3), ou seja o(n^-2). Com o kernel quártico sua massa é o(H). A mesma conclusão vale se d for fixo, mesmo que uma potência de d se inclua. Não precisamos de um resultado uniforme em d crescente para este alvo.

A proposta futura é comparar duas cotas de determinantes com a tenda localizada, não tentar diferenciar (2.9) sem controle do erro. Não construímos essa comparação nem transferimos os Teoremas A, B e C. O guia explica que a multiplicidade, obtida por iterações de theta lifts, é equilibrada contra seus custos e que a construção interage com a parte analítica pelo controle global. A localização acima é uma dedução nova no percurso do projeto, não uma alegação de que esteja provada no guia.

## 4. Contramodelo reforçado: peso em primos, classes de resíduos e segundo momento

Proposição condicional a GRH: existe b(p) em [0,2 log p] definido para primos reais p, e igual a log p fora de blocos disjuntos, tal que:
(i) para todos os j suficientemente grandes, b(p)=0 quando 4^j<p<(2^j+1)²;
(ii) para toda função f sobre os inteiros de módulo <=1, sup |sum_{p<=t} (b(p)-log p) f(p)| <= C sqrt(t), constante absoluta, independente de f;
(iii) para cada caráter de Dirichlet χ fixo, a perturbação de sua cauda integrada é O_χ((log y)^4/y). Em particular no caráter trivial ela tem essa ordem com constante absoluta;
(iv) a perturbação quadrática das somas em intervalos curtos satisfaz

    integral_1^T |Δ_χ(x+h)-Δ_χ(x)|² dx << T h,   1<=h<=T,     (5)

uniformemente em todos os caracteres, onde Δ_χ(t)=sum_{p<=t} (b(p)-log p)χ(p). Logo tanto as cotas clássicas de GRH para contagens torcidas quanto o segundo momento clássico de Selberg sob RH são preservados. Este modelo é uma medida aritmética ALTERADA, não o verdadeiro θ nem Λ.

### Construção e prova

Escolha n_j=2^j, X_j=n_j², Y_j=(n_j+1)², H_j=Y_j-X_j. Seja k_j=floor(log log X_j), m_j=lcm(1,...,k_j). Pelo TNP, log m_j=ψ(k_j)<=2k_j para j grande, logo m_j<=log² X_j. Tome j inicial suficientemente grande para k_j>=3 e todos os intervalos de modificação abaixo disjuntos. Para cada classe unitária r módulo m_j, remova a massa

    M_(j,r)=sum_{X_j<p<Y_j, p≡r mod m_j} log p.

Como X_j>m_j, todos os primos removidos pertencem a classes unitárias. Pelo Brun–Titchmarsh de Montgomery–Vaughan, eq.(1.12), no intervalo de comprimento H_j, o total M_j=sum_r M_(j,r) é O(n_j). Explicitamente #p<=2H_j/log H_j, e log p<=log Y_j, logo o quociente de logs é limitado. Não se assume existência de qualquer primo em cada janela para essa construção.

Entrada GRH: a cota padrão θ(x;m,r)=x/φ(m)+O(sqrt(x) log²(xm)), uniformemente em m<=x, (r,m)=1. Ver Ethan Simpson Lee (2023), Cor. 4.4 e eq.(37) (obtida por ortogonalidade), e Montgomery–Vaughan, Multiplicative Number Theory I, Thm.13.7. Escolha o comprimento de reparação

    L_j=ceil(K φ(m_j) sqrt(X_j) log² X_j)

com K absoluto suficientemente grande. Temos L_j=O(n_j log^4 X_j)=o(X_j); os blocos [X_j,Y_j+L_j] são disjuntos pois X_(j+1)=4 X_j. A massa disponível

    R_(j,r)=sum_{Y_j<p<=Y_j+L_j, p≡r mod m_j} log p

é >= L_j/φ(m_j)-O(n_j log² X_j) >= M_j >= M_(j,r) para K grande, uniformemente em r e j grande. Os extremos têm mesma escala X_j, log(m_j X_j)=O(log X_j), e m_j<=X_j; assim a aplicação de GRH é legítima. Defina b=0 no intervalo apagado, b(p)=(1+M_(j,r)/R_(j,r)) log p na reparação da classe r, b(p)=log p nos demais primos. Em caso M=0 não se altera a classe. Cada classe tem exatamente a massa removida reposta, e todos os pesos estão entre 0 e 2 log p.

A variação total da alteração δ(p)=b(p)-log p no bloco j é exatamente 2M_j=O(n_j). Pela progressão geométrica,

    sum_{p<=t} |δ(p)| <= C sum_{j: X_j<=t} n_j <= C' sqrt(t).  (6)

Isto prova (ii) para toda f limitada; em particular preserva, sob GRH, a ordem O(sqrt(x) log²(xq)) das contagens por caráter e em classes, inclusive para escolha adaptativa de q<=x. Não se afirma preservar constantes explícitas ótimas dos teoremas publicados.

Como m_j é múltiplo de todos q<=k_j, a soma de δ(p)χ(p) no bloco completo é zero para qualquer caráter desses módulos, por conservação exata por classes. Para χ de módulo fixo q, k_j>=q a partir de certo índice. As primeiras modificações podem deixar uma constante C_χ no acumulado Δ_χ(t), mas após esse índice Δ_χ(t)-C_χ é nulo fora dos blocos e tem módulo O(n_j) dentro deles. Portanto

    |integral_y^infinito Δ_χ(t) dt/t²|
      <= |C_χ|/y + C sum_{j: Y_j+L_j>=y} n_j(H_j+L_j)/X_j²
      <<_χ (log y)^4/y,

para y suficientemente grande em função de q, por soma geométrica (X_j~y no eventual bloco que contém y). No caráter trivial C=0. Isso prova (iii). Não se afirma uniformidade do resto pequeno da cauda em q móvel; a cota (6) é a que é uniforme nesse caso.

Por fim, Δ_χ(x+h)-Δ_χ(x)=sum_{p<=2T} δ(p)χ(p)1_{x<p<=x+h}. Para cada p a norma L2 em x∈[1,T] do indicador é <=sqrt(h). Minkowski e (6) dão

    ||Δ_χ(.+h)-Δ_χ(.)||_2 <= sqrt(h) sum_{p<=2T}|δ(p)| << sqrt(Th).

Isto prova (5). Se alterarmos Λ somente nos primos e deixarmos todas as potências próprias inalteradas, a diferença na soma de ψ é a mesma Δ. Pela cota clássica de Selberg sob RH (Languasco–Zaccagnini, eq.(22)), o modelo também satisfaz integral_1^T |ψ_b(x+h)-ψ_b(x)-h|² dx << Th log² T. Mais: caso o segundo momento real satisfaça a assíntota J(T,h)~Th log(T/h) na escala h~sqrt(T), a diferença das raízes quadradas dos momentos é O(sqrt(Th)); portanto essa assíntota LÍDER também é preservada. Não se afirma preservação de todos os restos de uma versão quantitativa da conjectura de correlação de pares. O modelo altera pesos, não zeros de funções L.

O resultado fortalece a etapa 114: o modelo tem suporte apenas nos primos (ou, para a versão ψ, pesos originais nas potências próprias), pesos comparáveis por cima aos reais, conserva as somas de TODAS as classes de módulos fixos após cada reparação suficientemente tardia, mantém estimativas de primeira e segunda ordem e tem infinitas janelas de massa prima zero. Isso prova a insuficiência desse conjunto de informações escalares sobre uma medida assim permitida. Não é contraprova a Legendre, a RH, a GRH, a fórmula de Euler de Λ, aos Teoremas A-C, ou à demonstração Alpöge–Claude. A identidade exata dos pesos log p nos primos não se preserva; é precisamente informação aritmética adicional que pode excluir o modelo.

## 5. Verificações e limitações

Código reciprocal_curvature_residue_test.js: corpo executado duas vezes em V8, na segunda execução antes da publicação do mesmo texto. Modelo finito usa pesos inteiros substitutos (comprimento binário de p) em vez de log p, e a oferta de reparação é encontrada por crivo em seis blocos finitos, não pela hipótese GRH. Nenhuma afirmação de simulação assintótica. Conservação por resíduos e variação total verificadas exatamente com denominador comum e BigInt. As identidades de tenda, invariância afim e kernel quártico foram verificadas por frações racionais (incluindo átomos fora e dentro do suporte); integração quártica pela expansão em potências de 1/u. O teste do segundo momento usa a soma exata de energias de intervalos via eventos inteiros, com e sem sinais adicionais. A aproximação do valor limite das constantes usa Simpson em ponto flutuante apenas como diagnóstico. O limiar é demonstrado analiticamente. Não foi encontrado executável Lean ou Lake no ambiente local; nenhum build remoto ou certificação foi solicitado.

Saída efetiva:
{
  "residueChecks": 59,
  "modulusChecks": 23,
  "weightChecks": 910,
  "repairChecks": 12,
  "tentChecks": 30,
  "atomChecks": 2300,
  "quarticChecks": 18,
  "energyChecks": 283,
  "removedPrimes": 186,
  "restoredPrimes": 362,
  "rows": [
    {
      "n": 16,
      "k": 2,
      "m": 2,
      "deleted": 7,
      "repairPrimes": 7,
      "repairLength": 48,
      "deletedMass": "63"
    },
    {
      "n": 32,
      "k": 3,
      "m": 6,
      "deleted": 9,
      "repairPrimes": 12,
      "repairLength": 82,
      "deletedMass": "99"
    },
    {
      "n": 64,
      "k": 4,
      "m": 12,
      "deleted": 14,
      "repairPrimes": 17,
      "repairLength": 132,
      "deletedMass": "182"
    },
    {
      "n": 128,
      "k": 4,
      "m": 12,
      "deleted": 24,
      "repairPrimes": 34,
      "repairLength": 340,
      "deletedMass": "360"
    },
    {
      "n": 256,
      "k": 5,
      "m": 60,
      "deleted": 53,
      "repairPrimes": 160,
      "repairLength": 1758,
      "deletedMass": "901"
    },
    {
      "n": 512,
      "k": 5,
      "m": 60,
      "deleted": 79,
      "repairPrimes": 132,
      "repairLength": 1618,
      "deletedMass": "1501"
    }
  ],
  "numerical": [
    {
      "n": 16,
      "n2D": 0.9403124773383411,
      "n2QuarticThreshold": 0.16223775038904864
    },
    {
      "n": 64,
      "n2D": 0.9845562177586381,
      "n2QuarticThreshold": 0.17048688247153918
    },
    {
      "n": 256,
      "n2D": 0.9961051643668581,
      "n2QuarticThreshold": 0.17252770992603458
    },
    {
      "n": 1024,
      "n2D": 0.999024152290379,
      "n2QuarticThreshold": 0.17303588565628134
    },
    {
      "n": 4096,
      "n2D": 0.9997559040712088,
      "n2QuarticThreshold": 0.17316278902936041
    }
  ]
}

Fontes conferidas nesta rodada:
- Michael O. Rubinstein, An outline of the shortened proof of the Riemann Hypothesis, v1.5.15, 11/12/2026, https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf , texto das eqs.(2.3),(2.8),(2.9) e páginas do esquema/construção inspecionadas. O próprio guia distingue as deduções escritas dos Teoremas A-C que repousam na formalização.
- Ethan Simpson Lee, The prime number theorem for primes in arithmetic progressions at large values, QJM 74 (2023), 1505–1533, https://doi.org/10.1093/qmath/haad031 , Cor.4.4, eq.(37); texto do artigo recuperado e conferido.
- H. L. Montgomery e R. C. Vaughan, The large sieve, Mathematika 20 (1973), 119–134, eq.(1.12), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf , página conferida visualmente.
- A. Languasco e A. Zaccagnini, Explicit relations between primes in short intervals and exponential sums over primes, arXiv:1212.5704v2, eq.(22), p.8, https://arxiv.org/pdf/1212.5704 , página conferida visualmente.
- Clay Mathematics Institute, comunicado de 04/12/2026, https://www.claymath.org/news/millennium-prize-problems-update/ . O comunicado reconhece a prova anunciada e verificada formalmente, e descreve a avaliação/compreensão humana em andamento. As dependências RH e GRH são rotuladas no sentido lógico, sem nova auditoria da prova externa.

Decisão: o alvo automórfico localizado é a norma módulo funções afins O(n^-2), com margem de constante explícita, ou a segunda diferença assinada correspondente. A obstrução anterior foi reforçada para medidas com suporte e controles muito mais aritméticos. Não obtivemos tal estimativa para a zeta ou para a medida de primos reais, não melhoramos R_Q dos quadrados próprios nem a cota atual do E_Q, e não executamos Lean. A originalidade científica não foi estabelecida e a dedução em texto requer revisão independente. Legendre continua em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
