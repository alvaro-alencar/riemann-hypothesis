# Etapa 63 — Precisão pontual arbitrária em escala logarítmica para as somas centradas

11/12/2026. HEAD inicial 055507931cd07967accd7307aca4c221513abfde. Lidos HEAD (62), etapa 61 e commit das etapas 34–35. Prova em texto, incondicional, sem reivindicação de originalidade. Em vez de outro certificado agregado, recuperamos a precisão de contagem que faltava à soma centrada A0 da etapa 34.

## 1. Resultado

Mantenha X=n², H=2n+1, B=(n+1)², W(t)=w((t-X)/H), kernel fixo da etapa 34 (integral 1, w e w' nulos nos extremos, segunda derivada limitada por partes). Q fixo, C_Q=zeta(2) prod_{p|Q}(1-p^-2). A(t)=sum_{d|t,d<=n} lambda(d) log(t/d²), A0(t)=sum_{d|t,d<=n} lambda(d), e A_Q,A0_Q são as somas ponderadas por W na janela aberta com (t,Q)=1.

Para todo real M>0, uniformemente sobre todas as bases inteiras n tendendo ao infinito,

    A0_Q(n) = O_{Q,w,M}(H/(log n)^M),
    A_Q(n) = 2 C_Q H + O_{Q,w,M}(H/(log n)^M).

Não há uniformidade em Q crescente. A0 está agora controlada abaixo da escala H/log n, não apenas o(H). A região livre de zeros clássica controla o modo zero; Vaughan e van der Corput controlam os demais.

## 2. Lema quantitativo de fases recíprocas

Para K,c>0 fixos, c<=|beta|<=(log n)^K, n/(log n)^K<=D<=n e qualquer intervalo J contido em [D,2D] e [1,n],

    sum_{d in J} lambda(d) 1_{(d,Q)=1} e(beta n²/d)
         = O_{Q,K,c}(n^(1-1/200)).

e(x)=exp(2 pi i x). Expoentes não otimizados.

**Quadrados e módulo.** lambda_Q=lambda*1_{b|rad(Q)}, lambda=mu*1_square (verificar nas potências de primos). Logo temos somas de mu(m)e(beta n²/(b a² m)), b|rad(Q), b a² m em J. Descartar a>n^(1/100) custa O_Q(n^(99/100)+sqrt n), por sum_a (n/(b a²)+1), a<=sqrt(n/b). Para a restantes, m é comparável a D/(b a²)>>_Q n^(98/100)/(log n)^K.

**Vaughan e Tipo I.** U=floor(n^(1/10)), mu_s=mu 1_{<=U}, mu_l=mu 1_{>U}. Exatamente,

    mu=2 mu_s - mu_s*mu_s*1 + mu_l*mu_l*1.

Expandir mu*mu*1=mu e mu_s*mu*1=mu_s prova o sinal. A primeira parcela é nula na faixa de m. Cf. Green–Tao, Quadratic uniformity of the Möbius function (2008), Lema 4.1, p.1876, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf (página conferida visualmente). Não usamos o teorema de nilsequências desse artigo.

No Tipo I, fixar s,t<=U, m=st r. A variável r está em faixa de comprimento comparável a R=D/(b a² st). Para f(r)=beta n²/(b a² st r), |f''| é comparável a |beta|n²/(b a² st R³). Pelo teste da segunda derivada,

    |sum e(f(r))| << R sqrt(|f''|)+1/sqrt(|f''|)
                   <<_{Q,K,c} sqrt(n)(log n)^{O_K(1)}.

Os dois termos são da ordem de sqrt(|beta|) n/sqrt(D) e D^(3/2)/(sqrt(|beta|) n b a² st). Somar sobre s,t,a custa O(n^(71/100)(log n)^{O_K(1)}). Fonte: Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf (página conferida visualmente).

**Tipo II.** Escreva mu_l*mu_l*1(m)=sum_{u v=m} mu_l(u)c(v), c(v)=sum_{d|v,d>U}mu(d). Ambos fatores >U; coeficientes limitados por tau(v)<<_epsilon v^epsilon. Use epsilon=1/400. Caixas diádicas [P,2P),[R,2R), trocando variáveis se necessário para P<=R. Em caixas não vazias PR é comparável a D/(b a²), P>>U, R>>_Q n^(49/100)/(log n)^(K/2).

Particione a variável de tamanho P em blocos de no máximo L=floor(n^(1/20)) consecutivos. Em cada bloco, Cauchy–Schwarz na variável de tamanho R remove seu coeficiente. Expanda o segundo momento: diagonal O(LR) antes das cotas dos coeficientes. Para p!=q no bloco, Delta=|p-q|<=L, a fase de correlação em r é

    g(r)=beta n²/(b a²) (1/p-1/q)/r,
    |g''(r)| comparável a F Delta/R,
    F=|beta| b a² n²/D².

Os cortes de produto restringem r à interseção de intervalos. O teste da segunda derivada dá

    |sum e(g(r))| << sqrt(R F Delta)+sqrt(R/(F Delta))
                   << R [sqrt(F L/R)+1/sqrt(F R)].

F está entre uma constante positiva e O_Q(n^(2/100)(log n)^{3K}). Após Cauchy–Schwarz, o módulo da soma de um bloco é

    O(L R n^(2 epsilon) [1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2)).

O último bloco, se menor, obedece ao mesmo majorante. Como P>>L, somar blocos troca L por O(P). Os termos sqrt(F L/R) e 1/sqrt(F R) são respectivamente O(n^(-21/100)log^{O_K(1)}n) e O(n^(-49/200)log^{O_K(1)}n). Assim a caixa custa O_{Q,K,c}(PR n^(-1/50)), já incluindo n^(2 epsilon). Somar O(log² n) caixas permite relaxar para n^(-1/60); somar em a usa sum_a D/(b a²)<<D. Tipo II O(n^(1-1/60)). Junto com a cauda dos quadrados e o Tipo I, isso prova o lema com margem no expoente. A divisão em blocos curtos é essencial: uma aplicação direta do teste da segunda derivada a todos os pares de uma caixa equilibrada pode perder a economia.

## 3. Poisson e modo zero

Na expansão da etapa 34, cada modo h para e|Q,d<=n tem amplitude H/(ed) vezes a transformada de w ou de w(v)log((X+Hv)/d²), em hH/(ed). Duas integrações por partes dão soma absoluta dos modos não nulos para cada d,e de ordem O_w((ed/H)(1+log(n/d))); para |h|>T há fator adicional O(1/T). Fixe K>M+2, eta=log^(-K)n, T=floor(log^K n). Para d<=eta n, erro total O_Q,w(n eta²(1+log(1/eta))+log n); para |h|>T, erro total O_Q,w(n/T), usando sum_{d<=n}d(1+log(n/d))=O(n²).

No resto, d>=eta n e 1<=|h|<=T, a fase beta=-h/e satisfaz o lema com c=1/Q. As amplitudes têm supremo e variação total limitados por uma potência de log n: H/(ed)=O(log^K n), derivada O(log^K n/d), argumento hH/(ed)=O(log^{2K}n) e derivada O(log^{2K}n/d); log interno O(1+log log n), derivada -2/d. Integrar o majorante fornece apenas fatores logarítmicos. Somação parcial, partição diádica e soma sobre h,e dão O(n^(1-1/200)log^{O_K(1)}n), logo O(H/log^M n). Não se troca um limite qualitativo de Kátai por frequências crescentes.

Frequência zero: a região livre de zeros clássica dá M_mu(y)<<y exp(-c0 sqrt(log y)) (ver Green–Tao, exemplo 1, p.1864). Convolução por quadrados e filtro finito de Q preservam esse tipo de cota com outra constante c0>0 (separe a<=y^(1/4) e a>y^(1/4)). Por somação parcial, as caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d são O_{Q,M}(log^(-M)n) para qualquer M. As séries valem respectivamente 0 e -zeta(2) prod_{p|Q}(1+1/p), pela série de Dirichlet zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s) e derivada em 1. Use M+2 nas caudas para absorver log n. Multiplicar pelo fator rho_Q H e, para A, aplicar a centralização, resulta em 0+O(H/log^M n) para A0_Q e 2 C_Q H+O(H/log^M n) para A_Q. A troca de log t por 2 log n na integral custa O(log n). Isso completa a prova.

## 4. Consequência e obstrução remanescente

Pelo dobramento da etapa 35,

    E_Q(n)+S_Q(n)+R_Q(n)=2 C_Q H+O_{Q,w,M}(H/log^M n).

Além disso A0(t)=0 no setor par. Para Q fixo e n suficientemente grande, a soma ponderada de A0 sobre compostos de paridade ímpar coprimos de Q é o negativo da contagem ponderada dos primos, a menos de O(H/log^M n). Vale em todas as janelas. Isso não dá uma cota para os primos, pois o termo composto pode ser negativo e não controlamos sua magnitude. Não há nova cota individual para E_Q ou R_Q. O ganho é tornar a soma A0 da etapa 62 utilizável na escala de contagem, eliminando o erro meramente o(H) da etapa 34. O próximo alvo é a informação conjunta de paridade dos cofatores.

## 5. Testes executados

centered_quantitative_test.js, executado em V8 antes do commit de código. Crivo SPF até 65536:
- 262144 verificações inteiras da identidade de Vaughan, U=2,8,32,128.
- 65536 verificações inteiras de lambda=mu*1_square.
- 196608 verificações inteiras do filtro coprimo Q=1,30,210.
- 24 verificações da expansão do segundo momento com cortes de produto, maior discrepância relativa 5.914643915244434e-16.
- 16 somas experimentais de fases h=1,3 e Q=1,210. Para h=1,Q=1, |sum|/n em (n/2,n] valeu 0.0165670004 (1024), 0.0154044859 (4096), 0.0028885018 (16384), 0.0048477814 (65536). Para Q=210: 0.0024060909, 0.0091350811, 0.0011837354, 0.0016762677.

As identidades usam inteiros exatos na escala testada (Int32Array, não BigInt). Fases e segundo momento usam ponto flutuante. Os testes não certificam estimativas assintóticas nem limiar efetivo. Sem revisão independente, formalização Lean ou avaliação de originalidade. Legendre e RH não demonstradas. Nenhum merge, PR ou build remoto solicitado.
