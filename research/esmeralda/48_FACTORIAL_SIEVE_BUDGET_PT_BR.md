# Etapa 48 — Nível 25 vezes maior e tolerância fatorial no crivo multiescala

10/12/2026. Base 18995b0beeecb752e10e877e4930be050bb4a62e (Etapa 47), com uso das Etapas 44 e 46. Extensão analítica em texto, incondicional quanto a RH, sujeita a revisão independente. Não é prova de Legendre/RH, nem reivindicação de originalidade. A melhora é quantitativa na relação entre a fronteira fixa de rugosidade e a tolerância, não uma nova cota inferior de primos.

## 1. Enunciado

Conserve X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²). Ponha

    F_z(n)=sum_t mu²(t)1_{P^-(t)>z} W(t) A(t).

Para K inteiro suficientemente grande, escolha

    c=1/[40(4K+6)], z=n^c, D=n^(1/40).

Existem constantes absolutas C,B>0, independentes de K, tais que

    limsup_{n->infty}|F_z(n)/H-2|
      <= C(1+c^-2) B^(2K+1)/(2K+1)!
         +2 exp(-gamma) integral_{1/c}^infty Dickman(t)dt.

A Etapa 47 tinha D=n^(1/1000), c=1/[1000(4K+6)] e tolerância geométrica 2^-2K. Aqui o mesmo K permite expoente c 25 vezes maior, e a tolerância fatorial substitui a geométrica. Os parâmetros são conservadores, não máximos. As constantes não foram efetivadas numericamente. Primeiro fixe K,c, depois tome n->infty.

Em particular, para eta->0 e T=log(1/eta), pode-se escolher K=ceil(T/log T) para eta suficientemente pequena, obtendo tolerância <=eta e

    c ~ log log(1/eta)/(160 log(1/eta)).

Justificamos isso na seção 6. Não se afirma erro o(H) para c fixo, nem que o limsup seja atingido.

## 2. Truncagem por blocos: manter o fatorial

Usamos exatamente os blocos de primos B_j da Etapa 47: z^(2^(-j-1))<p<=z^(2^-j), com k_j=2(K+j), par. As somas de recíprocos por bloco são <=C0 absoluto, pelo segundo teorema de Mertens (incluindo os blocos de extremos pequenos). As densidades rho_j=prod_{p in B_j}(1-1/p) são >=constante absoluta positiva, e rho=prod rho_j asymp 1/log z. Escreva U_j, L_j, G_j=U_j-L_j, U=prod U_j, G=sum_j G_j prod_{i!=j} U_i, como na Etapa 47. Bonferroni e telescopagem dão 0<=U-r_z<=G; em particular U,G>=0. Os coeficientes lambda_a de U têm módulo <=1, os g_b de G são 0 ou 1, pois os suportes das parcelas de G são disjuntos. O suporte total satisfaz

    a,b<=z^(sum_j(k_j+1)2^-j)=z^(4K+6)=D.

No modelo independente I_p de probabilidade 1/p, delta_j=E U_j e eps_j=E G_j. Exatamente

    0<=delta_j-rho_j<=eps_j
      <= C0^(k_j+1)/(k_j+1)!.

Escolha constante B>=max(1,3C0). Para K suficientemente grande (absoluto), as razões entre termos consecutivos na série B^(2K+2j+1)/(2K+2j+1)! são <=1/2. Assim sum_j eps_j<<e_K, e_K=B^(2K+1)/(2K+1)!. Multiplicando os fatores locais, sem perder constante por bloco,

    delta=E U=rho(1+O(e_K)),
    Delta=E G=O(rho e_K).

As constantes são absolutas. Isso substitui a conversão grosseira da Etapa 47 em 2^-2K. Para controlar sum_a lambda_a log a/a, use U>=0 e, para q=1/p,

    (1-q) sum_{a:p|a} lambda_a/a = E(U I_p)-q delta >= -q delta.

Logo sum_a lambda_a log a/a >= -delta sum_{p<=z}log p/(p-1) = -O(delta log z), por Mertens e soma parcial. O sinal é essencial para a majorante física.

## 3. Energia assinada: a cauda também admite fatorial

Agrupe os modos de Fourier por frequência racional nu=h/a=j/d reduzida. Seu coeficiente é alpha(d)=sum_{a:d|a}lambda_a/a, produto dos alpha_j(d_j) nos blocos. A energia completa do bloco é

    B_j^*=prod_{p in B_j}(1-1/p+1/p²) >=rho_j>>1.

Isso foi derivado na Etapa 44. Para a diferença entre alpha_j completa e truncada, a energia é

    sum_d d |alpha_j^full(d)-alpha_j(d)|²
      = sum_{a,b no bloco, omega(a),omega(b)>k_j}
               mu(a)mu(b) sigma(gcd(a,b))/(ab).

Todos a,b são livres de quadrados; sigma(m)=sum_{d|m}d. Tome módulos e relaxe apenas a condição sobre b. Para a fixo, a soma sobre todos b tem produto local: se p não divide a, o fator é 1+1/p; se p divide a, o fator é 1/p+(1+p)/p²=2/p+1/p². Portanto a cota para a cauda é

    prod_{p in B_j}(1+1/p)
       * sum_{a:omega(a)>k_j} prod_{p|a} (2p+1)/(p(p+1))
      <= exp(C0) sum_{m>=k_j+1}(3C0)^m/m!
      << B^(k_j+1)/(k_j+1)!.

A última desigualdade é uniforme (pode usar exp(3C0) como constante adicional), e o peso local é <=3/p. Pela desigualdade triangular da norma ponderada,

    sum_d d |alpha_j(d)|²
        <= B_j^* [1+C sqrt(B^(k_j+1)/(k_j+1)!)]².

A soma das raízes das caudas é O(sqrt(e_K)) para K grande, pois as razões entre termos também são limitadas abaixo de 1 após extrair raiz. Assim a energia global é

    sum_d d |alpha(d)|² << prod_j B_j^* <<rho.

Esta melhora local em norma é válida antes de truncar as frequências. O corte comum |nu|<=N^b usado abaixo preserva as coincidências; não se trunca h de modo independente do denominador.

## 4. Novo orçamento de Poisson e contagem física

Escreva n como antes. Escolha os três expoentes

    d0=1/40, b0=1/16, l0=1/16,
    D=n^d0, B0=floor(n^b0), R0=n^(1-l0).

Aqui B0 é o corte comum de frequências, não a constante B do fatorial. Vamos verificar de novo todas as perdas dependentes de D; não se transportam as cotas da Etapa 47 para o novo nível sem revisão.

Como c fixo, a redução de F_z aos pares u<=n, v>=1, f(u)=mu(u)r_z(u) da Etapa 47 custa o(H): os não livres de quadrados sobreviventes têm divisor quadrado p² com p>z; há O(H/z+n^(2/3)) inteiros afetados, e o peso absoluto por t é O(tau(t)log n). Use tau(t)<<_epsilon t^epsilon com epsilon suficientemente pequeno em função de c. Trocar r_z(v) por U(v) custa em módulo

    O(log n) sum_{u<=n,v>=1} U(u)G(v)W(uv).

Para estimar esta expressão, C(a,b)=sum_{u<=n,a|u; b|v} W(uv), a,b<=D. O modo zero de Poisson em v=bj é H/(ab)(log(n/a)+gamma)+O(1). Para u<=R0, a comparação soma-integral da função de variação limitada dá O(1) por u (uniforme em b), ou O(n^(1-l0)). Para u>R0 corte |h/b|<=B0. Duas integrações por partes em w dão cauda por b O(n/B0), pois por u a cauda é O(u/(H B0)). Para os modos mantidos em u~R>=R0/2, escreva u=a i, nu=h/b. O teste de segunda derivada em i dá

    O(sqrt(X |nu|/R)+R^(3/2)/(a sqrt(X |nu|)))
      << n^(1/2+(b0+l0)/2)+n^(1/2+d0/2).

A segunda parcela usa |nu|>=1/D. Supremos mais variações dos pesos são O(n^l0) (a terceira integração por partes controla a derivada de Fourier). Há O(D B0) modos e O(log n) blocos. Por soma parcial o erro oscilatório por a,b é O(n^(57/80) log n), pois 1/2+(b0+l0)/2+l0+d0+b0=57/80. As duas caudas têm expoente 15/16. Assim

    C(a,b)=H/(ab)(log(n/a)+gamma)+O(n^(15/16)).

Ao somar <=D² pares, inclusive o log n do peso físico, o erro é O(n^(79/80)log n)=o(H). A cota harmônica assinada da seção 2 dá para o termo principal O(H log n delta Delta) antes de multiplicar pelo log n. A substituição física total custa

    O(H c^-2 e_K)+o(H).

Isto não é uma desigualdade de Bonferroni sobre uma soma assinada: é o orçamento absoluto da diferença.

Fonte do teste de segunda derivada: S. W. Graham e G. Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2, p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf , página conferida visualmente nesta rodada.

## 5. Modos não nulos com o novo nível

Em u~R, amplitude original do modo h/a:

    H/(au) ghat_u(hH/(au)), g_u(v)=w(v)log((X+Hv)/u²).

Como antes, supremo mais variação << (1+log(n/R))/(a x) (1+|h/a|/x)^-2, x=R/H. Duas integrações por partes e derivadas em u (com terceira integração para a frequência derivada) justificam a cota uniformemente. A parte u<=R0 custa O(n^(1-2l0+2d0)log n)=O(n^(37/40)log n), somando o limite O((ua/H)(1+log(n/u))) por denominador, e a cauda alta |h/a|>B0 custa O(n D/B0)=O(n^(77/80)), somando O(u(1+log(n/u))/(H B0)) por denominador. Ambas são o(H).

Para R>=R0/2, a energia das amplitudes distintas agrupadas é O(V_R), V_R=(1+log(n/R))² H rho/R, pela seção 3 e a soma integral sobre numeradores. Para duas frequências distintas, D^-2<=|nu-nu'|<=2B0. O teste de segunda derivada na variável u dá

    O(sqrt(X |nu-nu'|/R)+R^(3/2)/sqrt(X |nu-nu'|))
      << n^(1/2+(b0+l0)/2)+n^(1/2+d0).

Há O(D² B0) modos antes de agrupar; a soma parcial dos produtos custa O(n^(2l0) (log n)²) por par, usando a cota de amplitudes e variações. O total não diagonal por bloco tem expoente

    max(1/2+(b0+l0)/2,1/2+d0)+2l0+4d0+2b0=73/80,

ou O(n^(73/80)(log n)²). É o(R V_R), pois R V_R>=H rho>>_c n/log n. Logo sum_{u~R}|z(u)|²<<R V_R. A norma de f no bloco tem quadrado <=sum_{u<=2R}U(u)=2R delta+O(D)<<R rho, pois R>=R0/2. Cauchy-Schwarz fornece O((1+log(n/R))sqrt(RH)rho) por bloco. A soma diádica é O(H rho)=o(H), sem Kátai. Todos os expoentes acima têm folga positiva e são verificados exatamente no script. Não se reivindica nível maior que n^(1/40).

## 6. Modo zero, relação c/eta e limite científico

O modo zero é o da Etapa 47, com a nova delta/rho=1+O(e_K):

    2 (delta/rho) exp(-gamma) integral_0^{1/c} Dickman(t)dt + o(1)

após dividir por H. Recorde a derivação: para s=1/c fixo, a medida de recíprocos dos primos z<p<=z^s, na coordenada log p/log z, converge para dt/t em [1,s]. Expandir mu(u)r_z(u) por tuplas ordenadas de primos distintos, dividindo por j!, e integrar o peso (s-sum t_i)_+ dá a integral de Dickman, pela sua expansão alternada; repetições custam o(1), pela soma de p^-2. Mertens dá rho log z->exp(-gamma). A integral total da função de Dickman é exp(gamma), e Dickman(t)<=1/floor(t)! pela equação integral t Dickman(t)=int_{t-1}^t Dickman(v)dv e monotonicidade. Assim a cauda da integral é <=2/floor(1/c)! para 1/c>=2.

Referência clássica: N. G. de Bruijn, 1951, https://research.tue.nl/en/publications/on-the-number-of-positive-integers-leq-x-and-free-of-prime-factor/ (registro original consultado; abertura do PDF original indisponível nesta rodada); a equação de atraso foi também conferida em https://encyclopediaofmath.org/wiki/Dickman_function . A derivação da cumulativa assinada e da massa total encontra-se na Etapa 47. Não alegamos ter auditado integralmente o artigo de de Bruijn. Mertens para produtos e recíprocos é a entrada clássica das Etapas 44–47.

Somando as seções 4–5 e o modo zero resulta o enunciado. Por Stirling, log e_K=-(2+o(1))K log K; a multiplicação por c^-2 não altera a ordem exponencial. Como 1/c=160K+240, a cauda de Dickman decai ainda mais depressa que a cota do crivo. Para T=log(1/eta), K=ceil(T/log T), temos K log K=(1+o(1))T. O lado direito do enunciado é exp(-(2+o(1))T), portanto <=eta para eta suficientemente pequena, com constantes absolutas mas sem limiar efetivo. O expoente c~log T/(160T). Este é um ganho na relação tolerância-fronteira, não uma comparação de valores finitos de F_z.

Para livres de quadrados, F_z=S'_n+E_z^sf com S'_n a massa ponderada dos primos, como nas etapas anteriores. Se não houver primo na janela, o resíduo deve ficar perto de 2H dentro da nova tolerância. A cota superior independente E_z^sf/H<2 com margem superior à tolerância NÃO foi obtida. O fatorial do erro é ainda apenas um limite superior; não certifica sinal negativo do erro total, nem autoriza aproveitar a correção de Dickman como prova de existência de primo. A próxima necessidade é um controle dos setores de paridade, e não mais otimizar indefinidamente o nível do crivo.

## 7. Testes, integridade e limites

O corpo de run em factorial_sieve_budget_test.js foi executado em V8 nesta rodada, e publicado a partir da mesma representação textual. Grupos: 3/3. Identidades em BigInt para a energia da cauda, fatorização dos pesos de linha, limite fatorial da média de Bonferroni, orçamento de suporte e expoentes racionais (denominador 400). O script verifica casos finitos e aritmética dos parâmetros, não as estimativas analíticas, nem certifica originalidade ou Lean. Não se alega execução Node separada.

Main e upstream preservadas; sem merge, PR, build remoto oneroso ou despesa iniciada. Publicação por atualização sem force, com verificação do HEAD e leitura do código e documento. Revisão independente, limiar efetivo e formalização Lean pendentes. Legendre e RH em aberto.
