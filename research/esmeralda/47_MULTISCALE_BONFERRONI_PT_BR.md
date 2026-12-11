# Etapa 47 — Crivo multiescala: fronteira n^c fixa com tolerância arbitrária

10/12/2026. Base e24419791da1c4749de3cc65b0b15a22cb9ff72c (Etapa 46); utiliza também as Etapas 25 e 44. Demonstração em texto, incondicional quanto a RH, sujeita a revisão independente. Não é prova de Legendre nem alegação de prioridade. A mudança é dividir os primos pequenos em blocos geométricos na escala logarítmica e truncar Bonferroni separadamente em cada bloco. Isso permite nível polinomial com expoente de rugosidade FIXO, pagando uma tolerância constante arbitrariamente pequena, não um o(H) para c fixo.

## 1. Proposição e quantificadores

Mantenha X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²). Seja r_z(t)=1_{P^-(t)>z} (r_z(1)=1) e

    F_z(n)=sum_t mu²(t)r_z(t) W(t) A(t).

Para cada tolerância eta>0 existe c>0 FIXO, dependente de eta, tal que

    limsup_{n->infty} |F_{n^c}(n)/H-2| <= eta.

Mais precisamente para inteiro K>=1, c=1/[1000(4K+6)], existe constante absoluta C tal que

    limsup |F_{n^c}/H-2| <= C(1+c^-2)2^(-2K)
                             +2 exp(-gamma) integral_{1/c}^infty Dickman(t)dt.

Aqui gamma é a constante de Euler e Dickman é a função rho clássica, denotada abaixo por Dk para não confundir com densidade de crivo. O lado direito tende a zero quando K cresce. Primeiro escolha K, depois fixe c, depois tome n->infty. Não se trocam esses limites. Esta é uma extensão distinta da Etapa 46, cujo c tendia a zero com n e cujo erro era o(H). Não é um enunciado de erro o(H) a c fixo.

## 2. Crivo por blocos com nível polinomial

Escreva z=n^c e divida os primos p<=z em blocos B_j definidos por z^(2^(-j-1))<p<=z^(2^(-j)), j>=0, omitindo os vazios. São disjuntos e cobrem todos os primos <=z. Mertens dá sum_{p in B_j}1/p<=C_0 absoluto, inclusive para o último bloco, cujos extremos são pequenos; rho_j=prod_{p in B_j}(1-1/p) é limitado inferiormente por constante absoluta positiva. Escreva rho=prod rho_j asymp 1/log z.

Fixe k_j=2(K+j), par. Para inteiro v, defina

    U_j(v)=sum_{e|v, p|e => p in B_j, e squarefree, omega(e)<=k_j} mu(e),
    L_j(v)=a mesma soma até k_j+1,
    r_j(v)=1_{nenhum p in B_j divide v}.

Bonferroni dá U_j>=r_j>=L_j e U_j>=0. A diferença G_j=U_j-L_j é a soma dos indicadores de divisibilidade pelos produtos de exatamente k_j+1 primos do bloco; logo é não negativa. Forme

    U(v)=prod_j U_j(v)=sum_a lambda_a 1_{a|v},
    G(v)=sum_j G_j(v) prod_{i!=j} U_i(v)=sum_b g_b 1_{b|v}.

Por telescopagem de produtos não negativos, 0<=U-r_z<=G (não se usa o produto das minorantes L_j, que podem ser negativas). Os suportes das parcelas de G são disjuntos como conjuntos de divisores: exatamente um bloco tem k_j+1 primos e os demais têm no máximo k_i. Portanto |lambda_a|<=1 e g_b em {0,1}. Cada divisor suportado é <= z^(sum_j (k_j+1)2^-j)=z^(4K+6)=n^(1/1000)=:D. A quantidade de divisores usados é <=D, não tau(Q_z).

No modelo independente I_p com probabilidade 1/p, escreva delta_j=E U_j, eps_j=E G_j. Então

    0<=delta_j-rho_j<=eps_j
      <= C_0^(k_j+1)/(k_j+1)! <= C_1 2^(-k_j).

O último limite vale com C_1 absoluto, porque 2^m C_0^m/m! <= exp(2C_0). Por independência entre blocos,

    delta=E U=sum_a lambda_a/a=prod_j delta_j=rho(1+O(2^-2K)),
    Delta=E G=sum_b g_b/b=sum_j eps_j prod_{i!=j}delta_i
           =O(rho 2^-2K).

As constantes são uniformes em K>=1, pois sum_j 2^-k_j=(4/3)2^-2K e rho_j>>1. Em particular 0<=delta-rho<=Delta.

## 3. Erro físico: distribuição de pares com dois módulos

A redução da Etapa 46 aos pares dá

    F_z= sum_{u<=n} mu(u)r_z(u) sum_v r_z(v) W(uv) log(uv/u²) + o(H).

A discrepância está suportada nos rugosos t com divisor p², p>z; o número de tais t é O(H/z+n^(2/3)), pelo argumento de contagem de quadrados da Etapa 46. Cada contribuição absoluta é O(tau(t) log n). Como c fixo, a cota elementar tau(t)<<_epsilon t^epsilon (epsilon escolhido menor que min(c,1/3)/4) já fornece o(H); nem precisamos de Shiu. Na janela, u<=n<v, e o log é positivo e <=log((n+1)²)=O(log n).

Substitua apenas r_z(v) por U(v), mantendo f(u)=mu(u)r_z(u) exato. O erro absoluto é

    <= O(log n) sum_{u<=n,v>=1} U(u)G(v)W(uv).

Não é lícito usar Bonferroni como desigualdade para uma soma assinada; a majorante acima é não negativa e estima o erro absoluto.

Para a,b<=D, seja C(a,b)=sum_{u<=n,a|u; v>=1,b|v} W(uv). Mostramos uniformemente

    C(a,b)= H/(ab) (log(n/a)+gamma)+ O(n^(199/200)+n^(29/30)+n^(3/5)).

Na verdade a estimativa de Poisson é mais do que suficiente; eis os parâmetros. Poisson na variável v=bj, frequência h, produz amplitude H/(bu) what(hH/(bu)) e fase -hX/(bu), com what a transformada de w. O modo zero soma H/(ab) vezes o harmônico até floor(n/a), que é log(n/a)+gamma+O(a/n). Para u<=n^(29/30), a diferença entre a soma física e seu modo zero é O(1) por u, por comparação integral para função de variação limitada (independente da malha), total O(n^(29/30)). Na faixa restante corte por |h/b|<=B=floor(n^(1/200)); a cauda alta por b após somar u custa O(n/B)=O(n^(199/200)), pela cota de Fourier de segunda ordem da Etapa 46. Restrição a a|u não aumenta o limite absoluto. Em blocos u~R>=n^(29/30)/2, escreva u=a i. Para nu=h/b!=0, a segunda derivada da fase em i é comparável a X |nu| a²/R³. Van der Corput dá

    O(sqrt(X |nu|/R)+R^(3/2)/(a sqrt(X |nu|)))
      << n^(1/2+(1/200+1/30)/2)+n^(1/2+1/2000).

Supremo mais variação da amplitude é O(H/R)=O(n^(1/30)), por integração por partes (w e w' nulos na fronteira; para a derivada de Fourier usa-se a terceira integração). Há O(bB) <= O(n^(1/1000+1/200)) modos e O(log n) blocos. A soma parcial fornece O(n^(3/5)) com folga. Este limite é para somas sem coeficiente de Möbius; não o transferimos para f. O erro harmônico O(H/(bn)) é O(1). Isso demonstra C(a,b).

Ao somar sobre a,b<=D com os coeficientes acima, multiplicar o erro por log n ainda dá o(H), pois D² n^(199/200) = n^(997/1000). O termo principal é

    H Delta [(log n+gamma)delta - sum_a lambda_a log a/a].

Para controlar o sinal do último termo use o modelo independente e U>=0 em todo estado. Para q=1/p,

    (1-q) sum_{a:p|a} lambda_a/a = E[U I_p]-q delta >= -q delta.

Multiplique por log p e some: sum_a lambda_a log a/a >= -delta sum_{p<=z} log p/(p-1) = -O(delta log z), por Mertens/soma parcial. Assim a majorante física é O(H log n delta Delta)+o(H), antes de multiplicar pelo log. A substituição em F_z custa

    O(H (log n)^2 rho² 2^-2K)+o(H) = O(H c^-2 2^-2K)+o(H).

A constante é absoluta. Os o(H) podem depender de K e c fixos. Este é o ponto em que o erro relativo do crivo é suficiente: o produto das duas densidades compensa os dois logaritmos; não se descartou o segundo termo harmônico.

## 4. Energia assinada: fatorização por blocos

Para a expansão U(v), agrupando as frequências r=h/a=j/d reduzidas com corte comum |r|<=B, a amplitude é

    H/u ghat_u(rH/u) alpha(d), g_u(v)=w(v)log((X+Hv)/u²),
    alpha(d)=sum_{a:d|a} lambda_a/a.

Cada d é livre de quadrados com primos <=z. Pela independência algébrica de blocos, alpha(d)=prod_j alpha_j(d_j), onde d_j é a parte de d em B_j. A energia sum_d d |alpha(d)|² é o produto das energias de bloco. Para cada bloco, a expansão completa tem energia B_j^*=prod_{p in B_j}(1-1/p+1/p²), como na Etapa 44. A cauda em norma quadrática satisfaz, como na Etapa 46,

    sum_d d |alpha_j^full(d)-alpha_j(d)|²
      <= 2^-k_j prod_{p in B_j}(1+5/p+2/p²) <= C_2 2^-k_j.

A desigualdade decorre de expandir a cauda, majorar módulos e inserir 2^omega(a)2^-k_j; os quatro estados de cada primo dão o produto local indicado. Como B_j^*>=rho_j>>1, a desigualdade triangular para a norma ponderada implica

    sum_d d |alpha_j(d)|² <= B_j^* (1+C_3 2^(-k_j/2))².

Multiplicar sobre j, usar sum_j 2^(-k_j/2)=2^(1-K) e prod_j B_j^* asymp rho, demonstra sum_d d |alpha(d)|² <<rho com constante absoluta. Não se perde uma constante por bloco: o produto dos fatores de erro converge uniformemente.

O resto não nulo da soma com U(v) segue literalmente o orçamento de Fourier da Etapa 46, que depende de |lambda_a|<=1, a<=D, não da forma do truncamento. Explicitamente, corte u<=n^(29/30) pelo limite absoluto O(n^(1-2/30+2/1000+o(1))); cauda |r|>B custa O(nD/B). Para R>=n^(29/30)/2, amplitudes agrupadas têm energia O(V_R), V_R=(1+log(n/R))² H rho/R, usando sum_{j!=0}(1+|j|/(d R/H))^-4<<d R/H. Pares distintos de frequências r,r' têm distância entre D^-2 e 2B. Teste de segunda derivada em u dá O(n^(1/2+(1/200+1/30)/2)+n^(1/2+1/1000)); soma parcial custa n^(2/30+o(1)), e há O(D^4 B²) pares antes de agrupar. O total não diagonal é O(n^(0.61+o(1))) por bloco, absorvido por R V_R>=H rho. Com U>=r_z, sum_{u<=2R}|f(u)|²<=2R delta+O(D)<<R rho. Cauchy-Schwarz dá O((1+log(n/R))sqrt(RH)rho), e a soma diádica é O(H rho)=o(H) para c fixo. Não se usa Kátai.

## 5. Modo zero correto para expoente fixo: correção de Dickman

Não se deve transportar a restauração de caudas de Möbius da Etapa 46 para c fixo. Naquela etapa log n/log z tendia ao infinito; agora s=1/c é constante. O modo zero dividido por H é

    delta sum_{u<=n} mu(u)r_z(u)/u [2log(n/u)+O(1/n)].

Defina medidas nu_z=sum_{z<p<=z^s} (1/p) delta_{log p/log z}. Mertens implica convergência fraca em [1,s] para dt/t. Para u rugoso livre de quadrados <=z^s, há no máximo floor(s) fatores. Expandir em tuplas ordenadas de primos distintos com peso (-1)^j/j!, e normalizar pelo log z, dá

    lim (1/log z) sum_{u<=n} mu(u)r_z(u) log(n/u)/u
       = sum_{j=0}^{floor(s)} (-1)^j/j!
          integral_{t_i>=1, sum t_i<=s} (s-sum t_i) prod dt_i/t_i.

O termo j=0 é s. Os produtos de medidas convergem fracamente; a função (s-sum t_i)_+ é contínua, e as tuplas repetidas custam o(1), pois sum_{p>z}1/p²=o(1) e a massa total é limitada para s fixo.

A expressão é integral_0^s Dk(t)dt, com Dk a função de Dickman. De fato a cumulativa da medida assinada delta_0+sum_{j>=1}(-1)^j f^{*j}/j!, f(t)=1_{t>=1}/t, satisfaz t Dk'(t)=-Dk(t-1) e vale 1 em [0,1], como derivado na Etapa 25; integrar a cumulativa equivale ao peso (s-sum t_i)_+. A integral total é exp(gamma): a transformada de Laplace da cumulativa em v>0 é exp(-integral_v^infty exp(-t)dt/t)/v, que tende a exp(gamma) quando v->0+. Dk é positiva, decrescente e <=1/floor(t)! pela equação integral tDk(t)=integral_{t-1}^t Dk. A cauda é positiva para todo s finito. Mertens dá rho log z -> exp(-gamma). Logo o modo zero, sem alegar que delta/rho converge, é

    2 (delta/rho) exp(-gamma) integral_0^s Dk(t)dt + o(1)
      = 2 - 2 exp(-gamma) integral_s^infty Dk(t)dt + O(2^-2K)+o(1).

O termo O(1/n) do log é desprezível por sum_{u<=n}1/u<=1+log n. A correção negativa de Dickman não é por si só um ganho para Legendre: o limiar para uma lacuna também se altera e o erro de truncagem pode exceder essa pequena correção.

## 6. Conclusão e limite

Combinar §§3–5 prova a estimativa da seção 1. Como c^-2=10^6(4K+6)^2, a tolerância tende a zero quando K->infty. Não calculamos constantes efetivas de entrada nem um K numérico que certifique determinada tolerância. Para t livre de quadrados a projeção ímpar de A é log t para t primo e zero para demais ímpares de Liouville, pela Etapa 35. Como todos os primos da janela excedem z,

    F_z(n)=S'_n+E_z^sf(n).

Em particular subtrair F_1=2H+o(H) (Etapa 42) permite eliminar, em soma ASSINADA, os compostos livres de quadrados de paridade par com algum fator <=n^c, com erro relativo arbitrariamente pequeno fixado antes de n->infty. Não se obteve cancelamento absoluto, nem o(H) para c fixo. Em eventual lacuna, o resíduo dos rugosos continua dentro da tolerância de 2H. O passo decisivo que falta é uma cota superior independente para esse resíduo que seja incompatível com a tolerância. O número de fatores restantes é limitado por floor(2/c)+1, mas a constante pode ser grande. A prova não resolve Legendre nem RH.

Fontes de entrada consultadas: Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf (página conferida visualmente nesta rodada). Mertens: J. Duker Lichtman, Mertens' prime product formula, dissected, DOI 10.1515/9783110754216-017, e a exposição de Lagarias, Euler's constant: Euler's work and modern developments, §§3.3,3.5, https://citeseerx.ist.psu.edu/document?doi=bc01ed06364499cec0f23b32d2480532ae9d6744&repid=rep1 (trechos textuais dos teoremas consultados, não revisão integral). Registro original de de Bruijn (1951), https://research.tue.nl/en/publications/on-the-number-of-positive-integers-leq-x-and-free-of-prime-factor/ (metadados e trechos indexados; abertura direta do PDF original indisponível). A função de Dickman e a transformada são clássicas; a construção multiescala foi derivada acima, não atribuída a esses autores como teorema deles. Não se alega novidade perante a literatura de crivos.

## 7. Testes e publicação

O corpo de run em multiscale_bonferroni_test.js foi executado nesta rodada em V8 e publicado a partir da mesma representação textual. Cinco grupos de verificações finitas: 1408 estados de subconjuntos para desigualdades pontuais e médias exatas; 4 fatorizações de energia; 30 identidades de momento assinado; 400 orçamentos de suporte; 200 coeficientes da cumulativa discreta de Dickman. A aritmética é inteira exata BigInt. Esses testes não certificam limites assintóticos, a prova de Poisson ou a originalidade; não se alega execução Node independente. Main preservada, sem merge, PR, builds remotos onerosos ou despesas iniciadas. Formalização Lean, revisão independente e limiar efetivo pendentes.
