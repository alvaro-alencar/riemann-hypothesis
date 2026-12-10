# Etapa 32 — Energia bilinear maximal para Liouville e von Mangoldt

10/12/2026. Continuação do commit e828ee24641e29b31d4f9dd56e2653b39c04594b. Demonstrações em texto sob RH, baseadas em técnicas clássicas de Mellin, Plancherel e médias de polinômios de Dirichlet. Não é uma prova de RH, de Legendre ou alegação de prioridade. A extensão abaixo melhora a dependência no número de fatores para coeficientes fixos no bloco, não uma cota pontual para todos os n.

## 1. Enunciado e distinção de quantificadores

Sejam N>=2, N<=n<2N, H_n=2n+1, W_n(x)=w((x-n²)/H_n), com w>=0, integral 1, suporte [0,1], w,w' nulos nas fronteiras e segunda derivada limitada por partes. Podemos tomar w(v)=30v²(1-v)². Para uma sequência complexa arbitrária alpha_r, 1<=r<=2N, fixada para todo o bloco, e um intervalo I de inteiros contido em [1,2N], escreva

    B_f(I,n)=sum_{r em I} alpha_r sum_{m>=1} f(m) W_n(rm),
    E_f(I,n)=B_f(I,n)-c_f H_n sum_{r em I} alpha_r/r,

onde f=lambda (Liouville), c_f=0, ou f=Lambda (von Mangoldt), c_f=1.

**Proposição (RH).** Para cada epsilon>0,

    sum_{N<=n<2N} max_I |E_f(I,n)|²
        <<_{epsilon,w} N^(2+epsilon) sum_{r<=2N} |alpha_r|²/r.

A constante é independente da sequência alpha, dos intervalos e de N. O máximo permite que o intervalo I varie com n, mas NÃO permite que os coeficientes arbitrários variem com n. A desigualdade vale para cada vetor de coeficientes, com a mesma constante; não se afirma que um mesmo conjunto excepcional funcione simultaneamente para todos os vetores. Isto difere da estimativa da Etapa 31 para a soma dos módulos de cada divisor.

## 2. Multiplicadores de Mellin

Sob RH, para sigma0>1/2 fixo e cada eta>0, temos

    zeta(s), 1/zeta(s) <<_{sigma0,eta} (1+|Im(s)|)^eta

para Re(s)>=sigma0 e |Im(s)|>=2 (usar a convergência absoluta à direita de 1+constante). Referência conferida visualmente nesta rodada: E. C. Titchmarsh, The Theory of the Riemann Zeta-function, 2a ed., revisada por D. R. Heath-Brown, cap. XIV, p.337, equações (14.2.5)-(14.2.6), https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf . A página PDF de índice 172 foi consultada visualmente.

As séries de Dirichlet de lambda e Lambda em Re(s)>1 são

    F_lambda(s)=zeta(2s)/zeta(s),
    F_Lambda(s)=-zeta'(s)/zeta(s).

A primeira é holomorfa em Re(s)>1/2 sob RH, e a segunda é meromorfa com único polo simples em s=1, resíduo 1. A estimativa precedente implica para ambas, em cada linha fixa sigma in (1/2,1),

    |F_f(sigma+it)| <<_{sigma,eta} (1+|t|)^eta.

Para lambda use convergência absoluta de zeta(2s). Para Lambda use Cauchy para zeta' em um círculo de raio fixo menor que (sigma-1/2)/2, e aplique as cotas de zeta e 1/zeta com expoentes eta/2; perto de t=0 a linha fixa não passa pelo polo. O mesmo controle nas partes altas do retângulo de deslocamento vale uniformemente em sigma<=Re(s)<=2.

Ponha P_I(s)=sum_{r em I} alpha_r r^(-s). A inversão de Mellin em Re(s)=2 e o deslocamento até sigma=1/2+eta, com 0<eta<1/4, dão exatamente

    E_f(I,n)=(1/(2pi)) integral_R F_f(sigma+it) P_I(sigma+it)
                                   tilde_W_n(sigma+it) dt,
    tilde_W_n(s)=integral_0^infty W_n(x) x^(s-1) dx.

O resíduo em 1 para Lambda é P_I(1) tilde_W_n(1)=H_n sum alpha_r/r. Para lambda não há resíduo. A transformada do peso decai como O_{n,w}((1+|t|)^-2) no retângulo, pois w e w' anulam-se nas fronteiras; o polinômio P_I é finito. Isso justifica as trocas, o deslocamento e as integrais convergentes. Não atravessamos a reta crítica.

## 3. Média quadrática do polinômio sem perda pelo número de fatores

O teorema de Montgomery–Vaughan fornece integral_{-T}^T |P_I|² << (T+2N) sum |alpha_r|² r^(-2sigma). Referência consultada: Sharp conditional moment bounds for products of L-functions, Q. J. Math. 76 (2025), §1.3, https://academic.oup.com/qjmath/article/76/2/683/8247762 .

Também basta uma prova direta: majorar a indicadora de [-T,T] por e exp(-t²/T²), integrar a expansão de |P_I|² e usar a transformada da gaussiana. O núcleo, após dividir pelo fator sqrt(pi)T, é exp(-T²(log r-log s)²/4). Para r,s<=2N, |log r-log s|>=|r-s|/(2N); logo cada soma de linha é O(1+N/T), comparando a série gaussiana com sua integral. O teste de Schur (ou 2|b_r b_s|<=|b_r|²+|b_s|²) dá a cota. Para T>=N, incluindo o corte baixo T=N,

    integral_{-T}^T |F_f(sigma+it) P_I(sigma+it)|² dt
      << T^(1+2eta) Q_I,
    Q_I=sum_{r em I} |alpha_r|²/r.

Na última passagem usamos r^(-2sigma)<=1/r. Não se supõe que alpha tenha cancelamento ou multiplicatividade.

## 4. Disjunção das janelas e ganho de energia

Defina g_n(v)=exp(sigma v) W_n(exp(v)), com suporte J_n=[2log n,2log(n+1)]. Os interiores dos J_n são disjuntos. A largura é O(1/N), e cada derivada no argumento de w custa O(N). Portanto

    ||g_n||_2² <<_w N^(4sigma-1),
    ||g_n''||_2² <<_w N^(4sigma+3).

Para a parcela |t|<=N, a transformada inversa de F_f P_I restrita a esse corte tem norma L²(R) ao quadrado << N^(1+2eta) Q_I, por Plancherel. A expressão de E é a integral contra g_n. Aplicando Cauchy–Schwarz em J_n e somando os suportes disjuntos, o quadrado da norma l² da parcela baixa é

    << N^(4sigma+2eta) Q_I.

Para T<|t|<=2T, T=2^j N, j>=0, integre duas vezes por partes na transformada de g_n e use o multiplicador F_f P_I/(it)^2. A mesma prova limita a norma quadrática por

    << N^(4sigma+3) T^(-3+2eta) Q_I.

A soma geométrica das normas, via desigualdade triangular em l² e convergência absoluta para cada n, fornece

    sum_n |E_f(I,n)|² <<_{eta,w} N^(2+6eta) Q_I.

Esta é a estimativa para um intervalo I fixo. Para o máximo, complete a lista de índices com zeros até a próxima potência de 2. Cada intervalo é união disjunta de O(log N) blocos diádicos, no máximo dois por comprimento. Cauchy–Schwarz dá, para cada n, o quadrado do máximo <= C log N vezes a soma de |E_f(J,n)|² sobre TODOS os blocos diádicos J. Some n e aplique a estimativa anterior. Em cada nível diádico, Q_J soma exatamente Q_[1,2N], e há O(log N) níveis. A perda é O(log² N), absorvida escolhendo eta suficientemente pequeno em função de epsilon. Isso demonstra a proposição.

## 5. Consequência sensível à paridade

Para alpha_r=lambda(r), tome I_n=(n^a,n^b] com 0<a<b<1 fixos. Temos Q_[1,2N]=O(log N). Para cada epsilon>0 (pode-se reduzir a epsilon<=1), Chebyshev aplicado com expoente epsilon/4 na proposição e limiar N^(1-epsilon/8) mostra que

    B_lambda(I_n,n)=o(H_n)

fora de O_{epsilon,w}(N^epsilon) janelas no bloco; por exemplo, o erro é O(H_n N^(-epsilon/8)). O mesmo conjunto excepcional serve a todos os intervalos I para esse vetor de coeficientes. A identidade de paridade da Etapa 31 então dá

    T_+(n)= H_n (b-a) log n+o(H_n),
    T_-(n)=-H_n (b-a) log n+o(H_n),

nas janelas não excepcionais, onde T_± usa o peso 1±lambda(rm) e os fatores lambda(r)lambda(m). O termo geométrico vem de Poisson e da série harmônica, como na Etapa 31. Isso é informação bilinear, mas não uma cota inferior para a massa de primos de todas as janelas. Não se afirma originalidade do uso de polinômios de Dirichlet.

A Etapa 33 aplica f=Lambda às faixas intermediárias de semiprimos e verifica uma obstrução de estabilidade dessa mesma norma. Os testes, executados de fato nesta rodada, e o hash estão na Etapa 33. Main e a prova upstream preservadas.
