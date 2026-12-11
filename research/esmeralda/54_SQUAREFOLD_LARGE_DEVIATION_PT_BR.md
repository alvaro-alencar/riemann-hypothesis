# Etapa 54 — Exceção comum polinomial incondicional e polilogarítmica sob RH

11/12/2026. Base 1b776e90d0a729c8dc292b612b004af190aa6236. Lidas as Etapas 52–53, 32, 36 e 05. Mudança: retirar a cauda dos quadrados próprios PONTUALMENTE antes de transferir uma estimativa de grandes desvios. Não se prova Legendre nem RH; as deduções em texto requerem revisão independente.

## 1. Resultados

Mantenha precisamente H_n, W_n, S_Q, R_Q, C_Q e M_N(n) da Etapa 53, com N<=n<2N, L=log log N. Então para cada epsilon>0, incondicionalmente,

    #{n: M_N(n)>L^-2} <<_epsilon N^(1/2+epsilon).

Sob RH, para o mesmo limiar e os mesmos módulos simultâneos,

    #{n: M_N(n)>L^-2} << (log N)^2 L^4 (1+log L)^2.

Mais geralmente sob RH, para tolerância fixa 0<eta<=1, a cardinalidade é O(eta^-2 (1+log(1/eta))² log² N) para N suficientemente grande em função de eta. Não se reivindica melhora dos melhores resultados clássicos para S_Q sozinho. O novo objeto é o controle comum de S_Q e R_Q em todos os módulos Q<=n^(1/20), sem pagar pelo número de módulos, e a melhora da Etapa 53. A antiga estimativa de norma l² incondicional permanece válida e não é substituída por uma norma l² polinomial aqui.

## 2. Cauda absoluta pontual

Escreva P_a(n)=sum_p log p W_n(a²p), B_a(n)=sum_m Lambda(m) W_n(a²m), A0=floor(N^(1/20)). O teorema 2 de Montgomery–Vaughan (1973), com módulo 1 e comprimento y=H_n/a², dá #p<=2y/log y em qualquer intervalo de comprimento y>1. Para a<=A0, log y asymp log N e log p<=log(4N²); logo P_a(n)<<H_n/a² com constante absoluta, todos n. A parte de potências próprias para a<=A0 é O(log N loglog N) por a: nenhuma potência par entra (a²m seria quadrado), e para cada expoente ímpar >=3 há no máximo uma base inteira pela concavidade. A soma sobre a<=A0 é desprezível após dividir por H_n.

Para a>A0, conte representações a²m na janela, não apenas inteiros distintos, como na Etapa 53: a<=n^(2/3) custa O(H_n/A0+n^(2/3)); acima, há O(n^(2/3)) valores de m e no máximo um a por m. Pesar por O(log N) dá erro relativo O((N^-1/20+N^-1/3)log N). Assim, para 1<=A<=A0, em toda janela e para qualquer subconjunto dos a>A,

    sum_{a>A} B_a(n)/H_n << 1/A + N^-1/20 log N.

Aqui B_a>=0, integral de w=1, sup w=15/8. O mesmo vale com coprimalidade. A cauda do termo principal é <=1/A. Esta estimativa é incondicional. Ela melhora a cauda trivial com log N/A que obrigava a manter muitos a. Todos os primos para a<=A0 superam Q<=n^(1/20), portanto a coprimalidade com Q se reduz à condição (a,Q)=1; potências excluídas são absorvidas pelo erro já estimado.

Escolha A=ceil(C0 L²), com constante absoluta C0 suficientemente grande para tornar a cauda conjunta e o erro de potências menores que L^-2/4 para N grande. Temos, uniformemente em n,

    M_N(n) <= sum_{a<=A} |P_a(n)/H_n-1/a²| + L^-2/4.

Também se pode substituir P_a por B_a na última desigualdade, aumentando C0 ou o limiar em N, pois a diferença acumulada é desprezível. Não há hipótese de cancelamento na cauda.

## 3. Transferência incondicional de grandes desvios

Fonte: D. Bazzanella, Primes between consecutive squares, Arch. Math. 75 (2000), 29–34, DOI 10.1007/s000130050469, versão do autor pp.4–5, equações (6)–(13). A demonstração de (6) dá

    meas {X<=x<=2X: |psi((1+xi)x)-psi(x)-xi x| >= 2 sqrt(X)/log X}
        <<_epsilon X^(3/4+epsilon).

Precisamos da uniformidade 0<xi<=C X^-1/2, C fixo. A prova publicada de (6) para xi_j usa a fórmula explícita (7), T=X^1/2 log^4 X, e o coeficiente c_rho(xi)=((1+xi)^rho-1)/rho com c_rho<<min(X^-1/2,1/|gamma|), que vale em toda essa faixa (pela integral em log(1+xi) e pela cota do numerador). As estimativas (11), (12) e (13) são aplicadas com esse majorante, sem limite inferior de xi, e o resto de (7) é O(X log² X/T). Assim a mesma dedução de (6) é uniforme nessa faixa; a constante C pode ser fixada a 4. Usamos o resultado publicado de densidade de Bazzanella, não deduzimos a estimativa (11) apenas da forma enfraquecida de Jutila com epsilon. As duas páginas foram inspecionadas visualmente. A troca de sinal da soma dos zeros, se adotada a convenção usual da fórmula explícita, não altera o desvio absoluto.

Fixe a<=A, X_a=N²/a², J=[n²/a²,(n+1)²/a²], y=H_n/a², V(x)=W_n(a²x), tau=L^-2/16, kappa=c1 tau, r=kappa/N, xi=exp(r)-1, c1 absoluta pequena. Para x em [X_a,4X_a], o comprimento xi x asymp kappa N/a² e é maior que N^(1/2) para N grande. Por Brun–Titchmarsh e log p<<log N, a contribuição de primos em (x,(1+xi)x] é O(kappa N/a²). Para as potências próprias nesse intervalo, a mudança na raiz quadrada é O(kappa/a) e nas raízes de ordem >=2 é também O(1), por concavidade, de modo que há O(1) bases por expoente e peso O(log N loglog N). Assim

    D(x)=psi((1+xi)x)-psi(x)-xi x, |D(x)| << kappa y

uniformemente, inclusive quando x coincide com inteiro (pontos de medida zero não importam). As mesmas cotas de peso de primos e potências, com comprimento O(y), valem para J alargado multiplicativamente por exp(r).

A identidade exata de Fubini é

    (1/r) integral V(x) [psi(exp(r)x)-psi(x)] dx/x
      = sum_m Lambda(m) (1/r) integral_{m exp(-r)}^m V(x) dx/x.

O intervalo de integração é À ESQUERDA de m (a orientação é oposta à da Etapa 53 para a diferença retrospectiva). V é globalmente Lipschitz com constante O(1/y); dentro da faixa alargada, |m-x|<<r X_a<<kappa y. A média à direita difere de V(m) por O(kappa). Só contribuem m na faixa alargada, de massa total O(y) pelo parágrafo anterior. Como integral V(x)dx=y e xi/r=1+O(r), concluímos

    B_a(n)-y = (1/r) integral_J V(x) D(x) dx/x + O(kappa y),

uniformemente para a<=A. Escolha c1 pequena o bastante para o último erro ser <=tau y/4. Se |B_a(n)-y|>tau y, então o módulo da integral ponderada é >=3 tau y/4.

Seja E_a o conjunto excepcional de Bazzanella nos dois blocos [X_a,2X_a] e [2X_a,4X_a] com o MESMO xi; o limiar em cada bloco é 2 sqrt(X)/log X. Temos xi<=4 X^-1/2 nos dois blocos. Fora de E_a, |D|<<N/(a log N), e portanto a contribuição ao integral com 1/r é O(y a/(kappa log N))=o(tau y), uniformemente a<=C0 L². Dentro de E_a, |D|<<kappa y e 1/(rx)<<1/(kappa y), de modo que a contribuição em módulo é <=C meas(E_a intersect J). Assim cada janela ruim para este a exige

    meas(E_a intersect J) >> tau y.

Os interiores de J são disjuntos em n para cada a. A medida total de E_a é O_epsilon(X_a^(3/4+epsilon)). Logo o número de n com |B_a(n)-y|>tau y é

    <<_epsilon tau^-1 N^(1/2+2epsilon) a^(1/2-2epsilon).

Faça a união apenas dos A=O(L²) índices a, não dos módulos. Fora dessa união, a soma normalizada dos erros até A é <=tau sum a^-2<=2tau. Juntando a cauda, M_N(n)<=L^-2. Os fatores em L e a são absorvidos redefinindo epsilon, provando a primeira estimativa. Este é um controle de grandes desvios e não uma cota de quarto momento pontual. A transferência é nossa dedução do resultado publicado, com atenção às escalas e à tolerância variável.

## 4. Sob RH: norma individual logarítmica sem N^epsilon

Use a fórmula explícita suavizada das Etapas 03, 05 e 32. Para g_n(v)=exp(v/2) W_n(exp(v)), ela fornece

    B_a(n)-H_n/a²
      = -a^-1 sum_gamma exp(-2i gamma log a) integral g_n(v) exp(i gamma v) dv
        - sum_{j>=1} a^(4j) tilde W_n(-2j),

onde tilde W_n(s)=integral W_n(x)x^(s-1)dx, zeros contados com multiplicidade e ambos os sinais. A identidade vem da transformação de Mellin de W_n(a²x), a^{-2s} tilde W_n(s). O termo trivial é O(a^4/N^5) para a<=A0, pois tilde W_n(-2j)<<H_n N^(-4j-2) e a²/N²=o(1). O kernel e sua primeira derivada anulam-se na fronteira; a série de zeros converge absolutamente por duas integrações por partes. A fórmula assume RH para colocar todos os zeros em Re(s)=1/2. A escala a^-1, não a^-2, é essencial.

Em um intervalo de comprimento limitado que contém todos os suportes de g_n, a estimativa elementar da Etapa 05 dá

    integral |sum_{|gamma|<=2T} b_gamma exp(i gamma v)|² dv
        << log(2T) sum |b_gamma|².

Prova: majorante suave do intervalo, núcleo de Fourier O((1+|gamma-gamma'|)^-2); contagem O(log(2T)) por intervalo unitário, soma de linhas e 2|b b'|<=|b|²+|b'|². A constante não depende da translação do intervalo, das fases, nem de a.

Os suportes de g_n são disjuntos e ||g_n||²_2<<N, ||g_n''||²_2<<N^5. Para |gamma|<=N, Cauchy-Schwarz em cada suporte e soma fornecem energia l² << N * N log² N, antes do fator a^-2. Para T<|gamma|<=2T, T=2^j N, integre duas vezes por partes e use b_gamma=exp(-2i gamma log a)/(i gamma)^2; a energia l² é <<N^5 T^-3 log²(2T). A soma geométrica das normas em l² é O(N log N). Dividir por H_n>=2N e incluir o fator a^-1 e o termo trivial dá

    || B_a(n)/H_n-1/a² ||_{l²(N<=n<2N)} << (log N)/a.

Não se usa uma estimativa de Lindelöf com epsilon que perderia uma potência. A norma do termo trivial após normalizar é O(a^4 N^-11/2), absorvida para a<=A0. A desigualdade triangular sobre a<=A dá norma O(log N (1+log A)). Pela seção 2, M_N>L^-2 implica a soma dos módulos dos erros >L^-2/2. Chebyshev fornece O(L^4 log² N (1+log L)^2), pois A=O(L²). Para eta fixo, use A=ceil(C0/eta), o mesmo raciocínio dá O(eta^-2 log² N (1+log(1/eta))²). Nenhum argumento elimina o último evento excepcional; o método permanece de segundo momento sob RH.

## 5. Fontes, testes, limites

Fontes primárias: Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, teorema 2, p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Bazzanella, versão do autor https://iris.polito.it/retrieve/handle/11583/1397858/e384c42d-e02c-d4b2-e053-9f05fe0a1d67/Primes-between-squares.pdf , pp.2,4,5. As páginas relevantes foram visualizadas. As estimativas de zeros usadas na seção 4 são as das Etapas 03 e 05, rederivadas no nível da norma necessário aqui. Não reivindicamos novidade na técnica de Bazzanella ou de Selberg.

Testes: corpo de run de squarefold_large_deviation_test.js realmente executado em V8, publicado a partir de sua representação textual. Relatório: {"folds":200,"tails":860,"powers":41,"fubiniCases":45,"maxErr":2.1472601474670228e-10,"envelope":3750}. Dobramentos, pesos polinomiais escalados e contagens físicos usam inteiros exatos, substituindo log p por p no teste de dobramento. O teste de Fubini usa quadratura de Simpson em coordenada logarítmica, ponto flutuante e suporte cortado nos pontos de salto, não certificação numérica de erro assintótico. O teste de envelope usa inteiros artificiais, não pressupõe distribuição aleatória. Não se alega execução em Node separada ou Lean.

Limite: incondicionalmente a cardinalidade melhora de N vezes um fator logarítmico para N^(1/2+epsilon); sob RH melhora de N^epsilon para polilogaritmos. Mas estas não são cotas inferiores pontuais para a massa de primos, e o contramodelo local da Etapa 53 continua compatível nas janelas boas. Nem a transferência de grandes desvios nem a nova cauda provam que os conjuntos excepcionais são vazios. A cota global de E_Q em todas as janelas permanece aberta. A próxima direção deve ser um dado sensível à paridade DENTRO de uma janela excepcional, não outra otimização meramente da cardinalidade. Sem limiar efetivo, revisão independente ou originalidade estabelecida. Main e upstream preservados; sem merge, PR, gasto externo ou build remoto solicitado. Commit [skip ci].
