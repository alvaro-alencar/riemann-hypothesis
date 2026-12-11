# Etapa 64 — Inversão quadrática com economia de potência nos modos não nulos

11/12/2026. HEAD inicial d780c9841f88841f7e8bc716b4969a3ae57c8028 (63). Lidas 34–35, 38, 40–41, 43, 45, 49–50, 53, 62–63. Prova em texto, não revisada independentemente, sem alegação de originalidade. A decisão é transportar quantitativamente Vaughan da etapa 63 para a inversão quadrática da etapa 40, inclusive com Q crescente. Não invocamos a etapa 63, enunciada para Q fixo, fora da sua faixa: refazemos os orçamentos.

## 1. Enunciado

X=n², H=2n+1, B=(n+1)², W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1] e zero fora. A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²), A0(t)=sum_{d|t,d²<t} lambda(d). Para j=0,1 escreva A1=A e C_j(t)=sum_{a²|t} mu(a) A_j(t/a²). Escreva C_Q^*=sum_{(t,Q)=1} W(t) C_1(t), C_{0,Q}^*=sum_{(t,Q)=1} W(t) C_0(t), c_Q=zeta(2)prod_{p|Q}(1-p^-2).

Fixe delta=1/10000, eta=1/40000. Uniformemente para TODOS os inteiros n suficientemente grandes e 1<=Q<=n^delta,

    C_Q^*=2H+O(H exp(-c sqrt(log n))),
    C_{0,Q}^*=O(H exp(-c sqrt(log n))),

com c>0 absoluto. Sob RH, as duas estimativas valem com erro O(n^(1-eta)). A mesma prova sem a inversão (a=1) fornece A_Q=2c_Q H e A_{0,Q}=0, com os mesmos respectivos erros. A hipótese RH só entra no modo zero. A parte não nula da expansão truncada e a cauda física da inversão têm economia de potência incondicional.

Não se obtém uma assíntota de S_Q= sum W Lambda. Pela etapa 40, C_Q^*=S_Q+E_Q^* exatamente, onde E_Q^* é a projeção par da função corrigida; o termo original E_Q não é idêntico a E_Q^*. A seção 5 controla essa diferença na fronteira de rugosidade apropriada.

## 2. Lema de fases recíprocas com parâmetros polinomiais

Para n^(1-4delta)<=D<=n, J contido em [D,2D] e [1,n], n^(-3delta)<=|beta|<=n^(8delta), Q<=n^delta, vale

    sum_{d in J} lambda(d) 1_{(d,Q)=1} e(beta n²/d) << n^(199/200).

Aqui e(x)=exp(2 pi i x). A identidade lambda_Q=lambda*1_{b|rad(Q)}, lambda=mu*1_square, segue nas potências de primos. Expanda d=b k² m. Os k>n^(1/100) custam, para cada b, O(n^(99/100)+sqrt n), por contar m e somar k^-2; somar b custa no máximo n^delta. Para os demais, m está em faixa comparável a D/(b k²)>>n^(98/100-5delta).

Ponha U=floor(n^(1/10)), mu_s=mu 1_{<=U}, mu_l=mu 1_{>U}. A identidade mu=2mu_s-mu_s*mu_s*1+mu_l*mu_l*1 decorre de mu*1=epsilon de Dirichlet. A primeira parcela desaparece. Para Tipo I fixe s,t<=U e escreva m=st r, r~R=D/(b k² st). A segunda derivada da fase beta n²/(b k² st r) é comparável a |beta|n²/(b k² st R³). A cota de van der Corput é

    O(sqrt(|beta|) n/sqrt D + D^(3/2)/(sqrt(|beta|) n b k² st))
        = O(n^(1/2+6delta)).

Somar b,k,s,t custa no máximo n^(delta+1/100+1/5), logo Tipo I O(n^(71/100+7delta)).

Para Tipo II escreva m=uv com pesos mu_l(u), c(v)=sum_{j|v,j>U} mu(j), ambos fatores >U; use tau(v)<<v^(1/400). Em caixa diádica P<=R, PR~D/(b k²), R>>n^(49/100-5delta/2), P>>U. Particione a menor variável em blocos de comprimento L=floor(n^(1/20)); Cauchy-Schwarz na maior variável. A correlação de p,q no bloco, Delta=|p-q|>=1, tem fase g(r)= beta n²/(b k²) (1/p-1/q)/r. Em todo o intervalo de corte comum do produto, |g''|~F Delta/R, com

    F=|beta| b k² n²/D²,
    n^(-3delta)<<F<<n^(2/100+17delta).

O teste de segunda derivada dá O(R[sqrt(F L/R)+1/sqrt(F R)]). A diagonal custa O(LR) antes dos pesos; a soma do bloco é O(LR n^(1/200)[1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2)). Os dois termos não diagonais são O(n^(-21/100+39delta/4)) e O(n^(-49/200+11delta/4)), ambos menores que O(n^-1/20). Somar blocos (P>>L) dá O(PR n^-1/50). Caixas O(log² n), b no máximo n^delta, e sum_{k} D/(b k²)<<D. Absorvendo log² n por n^(3/1000), resulta O(n^(1-1/50+delta+3/1000)), menor que n^199/200. A cauda k e Tipo I também são menores. Isso prova o lema, incluindo intervalos parciais e beta negativo.

Fontes consultadas visualmente: Green–Tao, Quadratic uniformity of the Möbius function, pp.1864 e 1876, exemplo 1 e lema 4.1, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . As deduções para a fase recíproca são nossas, não enunciados atribuídos a esses autores.

## 3. Inversão quadrática e Poisson

Trunque a<=T=floor(n^delta). O número de inteiros t na janela com algum a>T, a²|t, é O(H/T+n^(2/3)), contando representações até a<=n^(2/3) por múltiplos e acima disso por cofatores t/a²=O(n^(2/3)); para cada cofator m, o intervalo (n/sqrt m,(n+1)/sqrt m) tem comprimento <=1. Por inteiro a soma absoluta de todos os termos da inversão é O(tau(t)^2 log B). A cota elementar tau(t)<<_eps t^eps para cada eps>0 permite usar tau(t)^2<<n^(delta/4). Portanto a cauda física custa O((H/T+n^(2/3)) n^(delta/4)log n)=O(n^(1-eta)). Não precisamos de Shiu para esta cauda polinomial. A cota de divisor segue multiplicando (j+1)<=p^(eps j) para p suficientemente grande e absorvendo os finitos primos menores em constantes.

Para a<=T, (a,Q)=1, escreva U_a=n/a, X_a=X/a², H_a=H/a². O corte d²<t na janela reescalada é exatamente d<=floor(n/a): não há inteiro estritamente entre n/a e (n+1)/a. Expanda a coprimalidade do cofator por divisores e|rad(Q), com peso mu(e). Poisson tem amplitude

    H_a/(ed) ghat_d(h H_a/(ed)),
    fase e(-h X_a/(ed)),

onde g_d(v)=w(v)log((X_a+H_a v)/d²) ou w(v) para j=0. Duas integrações por partes são válidas pois w,w' anulam-se nos extremos; a soma absoluta dos modos h!=0 é O(ed/H_a (1+log(U_a/d))) por d. Para d<=n^(1-4delta), somar custa O(n^(1-6delta) e log n) por a,e. Somar a,e custa O(n^(1-3delta)log n). Para |h|>floor(n^(8delta)), a mesma cota tem fator adicional n^(-8delta). Como U_a²/H_a~n, a soma total é O(n^(1-8delta+3delta)log n). Ambos são O(n^(1-eta)).

No restante, d>=n^(1-4delta), 1<=|h|<=n^(8delta), beta=-h/(a²e) está na faixa da seção 2. A amplitude de Poisson tem supremo e variação total em cada bloco diádico O(n^(16delta)log n): o prefator H_a/(ed)<<n^(4delta); o argumento h H_a/(ed)<<n^(12delta); derivar o prefator, log interno e argumento em d introduz 1/d. O supremo de ghat e sua primeira derivada é O(log n) pela integral em v. A soma parcial usa o lema em subintervalos arbitrários, com D>=n^(1-4delta) escolhendo os blocos a partir desse corte. Somando a,e,h e blocos obtemos O(n^(199/200+26delta)log² n)=O(n^(1-eta)). Nenhuma troca ilegítima de limites em a ou Q.

## 4. Modo zero, sem RH e sob RH

Da região livre de zeros clássica, sum_{m<=y} mu(m)<<y exp(-c0 sqrt(log y)); pela convolução com quadrados, o mesmo vale para lambda, com outra constante positiva (separar k<=y^1/4 e a cauda). Para y>=U_a>=n^(1-delta), o filtro lambda_Q=lambda*1_{b|rad Q} preserva a cota uniformemente: b<=n^delta, y/b>=y^(1-2delta), sum_{b|rad Q}1/b<=1+log Q. Absorver log Q no exponencial com constante reduzida. Soma parcial controla as caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d por O(exp(-c1 sqrt(log n))), uniformemente, incluindo um fator log n adicional se necessário.

A série F_Q(s)=zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s) satisfaz F_Q(1)=0, F'_Q(1)=zeta(2)prod_{p|Q}(1+1/p). Portanto, com rho_Q=phi(Q)/Q, o modo zero de cada a vale

    rho_Q H_a sum_{d<=U_a} lambda_Q(d)/d [J_a-2log d]
       = 2 c_Q H_a + O(H_a exp(-c2 sqrt(log n))),

J_a=integral w(v)log(X_a+H_a v)dv=O(log n). Para j=0 o modo zero é O(H_a exp(-c2 sqrt(log n))). Somar H_a usa sum a^-2 convergente. Restaurar a>T no termo principal custa O(H/T) porque c_Q<=zeta(2). A identidade de Euler sum_{(a,Q)=1} mu(a)/a²=1/c_Q fornece exatamente 2H. Para a=1 isolado, o termo principal permanece 2c_QH. Os erros de potência das seções 2–3 são absorvidos no exponencial. Isso demonstra os enunciados incondicionais.

Sob RH, a cota clássica M(y)<<_eps y^(1/2+eps) está em Titchmarsh, The Zeta-Function of Riemann (1930), seção 5.21, p.78, https://brittlebooks.library.illinois.edu/brittlebooks_closed/Books2011-10/titced0001zetof/titced0001zetof.pdf (página conferida). Basta escolher eps=1/4. A convolução com quadrados preserva O(y^3/4), por sum k^-3/2 convergente; o filtro coprimo custa no máximo Q, e soma parcial controla as caudas por O(Q U_a^-1/4 log n) e um fator log n adicional no modo zero. Com Q<=n^delta e U_a>=n^(1-delta), o erro é O(H n^(delta-(1-delta)/4)log² n)=O(n^(1-eta)). Todas as demais estimativas são incondicionais. Não se confunde esse resultado com RH demonstrada.

## 5. Cota pontual para R_Q e para a diferença do setor par

A seguinte cota é independente de RH e vale para qualquer Q, sem limite de tamanho:

    0<=R_Q(n)<<H(c_Q-1)+H/(log n)^2+n^(2/3)log n+(log n)^5.

Prova: repita a divisão física acima com T0=floor((log n)^3) para o peso R_Q da etapa 35, cada representação a²m custando O(log n). Para a>T0 isso dá O(H/log² n+n^(2/3)log n). Para a<=T0, as potências próprias m=p^k, k>=2, têm no máximo uma base por expoente no intervalo reescalado, pois a função x^(2/k) é 1-Lipschitz para x>=1 e o intervalo para x tem comprimento 1/a. Total O(T0 log² n). Para m primo, Brun–Titchmarsh (Montgomery–Vaughan, The Large Sieve, 1973, teorema 2 e (1.12), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf , página conferida) limita cada soma por O((H/a²) log B/log(H/a²))=O(H/a²), uniformemente. Ignorar a condição (m,Q)=1 é legítimo para a majorante positiva; conservar (a,Q)=1 e somar dá H(c_Q-1). Esta prova não esconde dependência em Q.

Escolha z=delta log n/2 e Q_z=prod_{p<=z}p. Pelo TNP, theta(z)<=2z para z suficientemente grande, então Q_z<=n^delta. Pelo produto de Euler e pi(y)<<y/log y, c_{Q_z}-1<<sum_{p>z}p^-2<<1/(z log z), por soma parcial. Resulta, em TODAS as janelas, com esse Q móvel,

    R_{Q_z}(n)=O(H/(log n log log n))=o(H/log n).

Pelas identidades das etapas 35 e 40, A_Q=E_Q+S_Q+R_Q e C_Q^*=E_Q^*+S_Q. Subtraindo as duas assíntotas uniformes já provadas,

    E_Q-E_Q^* = 2(c_Q-1)H - R_Q + O(H exp(-c sqrt(log n))).

Logo |E_{Q_z}-E^*_{Q_z}|=O(H/(log n log log n)). Isso controla a contaminação assinada por quadrados no setor par na fronteira móvel, sem supor que cada termo seja positivo. Não se conclui que E^*_Q seja menor que (2-epsilon)H, que continua sendo o obstáculo de Legendre. O erro de quadrados fica abaixo da escala de contagem H/log n nessa fronteira. A constante delta é deliberadamente conservadora; o resultado não é uniformidade para Q<=n^1/20 nem rugosidade n^c.

## 6. Testes efetivamente executados

quantitative_square_inversion_test.js: corpo da função run executado no ambiente V8, publicação da mesma representação textual. Crivo SPF até 262144. Foram processados 1655347 pares de divisores, 262143 verificações conjuntas da fórmula direta C_j(t)=sum_{rs=t,r<s} lambda(r)2^omega(gcd(r,s)) vezes 1 (j=0) ou log(s/r) (j=1), 131235 testes da projeção ímpar para Lambda, 3280 cortes reescalados, 24 verificações ponderadas em BigInt das identidades de inversão e paridade, 35 cotas de contagem da cauda e 9 verificações de orçamentos de expoentes em unidades de 1/40000. Os testes de logaritmos exatos usam peso aditivo inteiro p%13+1 em lugar do log p. Após publicar o script, ajustamos a contagem do fator b no orçamento de Tipo I (+7delta em vez de +6delta), e explicitamos as duas somas em a,e; os nove orçamentos corrigidos foram reexecutados e passaram. O restante do código não foi alterado nessa correção. Os relatórios com logs reais usam ponto flutuante.

Valores diagnósticos de C_Q^*/H, para Q=1 e Q=210 respectivamente: n=128: 1.9128405004, 1.6994622405; n=256: 1.9639936776, 1.7822114418; n=511: 1.9548644641, 1.8660771241. Os Q=210 nestas bases finitas não estão na faixa Q<=n^delta; são apenas testes das identidades. A faixa assintótica com delta minúsculo exige n enormes. Nenhum teste certifica van der Corput, RH, a constante c, o limiar ou a originalidade. Sem revisão independente ou Lean. Main preservada pelo escopo das escritas; sem force, merge, PR, build remoto solicitado ou despesa externa. Legendre e RH permanecem em aberto.
