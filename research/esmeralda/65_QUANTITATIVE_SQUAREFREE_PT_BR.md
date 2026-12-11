# Etapa 65 — Restrição física a livres de quadrados com precisão de contagem

11/12/2026. Base 789d93700cd7615a9f26756dee1f55853de7d79e (64). Lidas 34–35, 42–45, 49–51, 62–64. A inversão da etapa 64 não equivale a restringir fisicamente a soma a livres de quadrados. Aqui reforçamos as etapas 42–45, aplicando Vaughan diretamente à Möbius restrita. Prova em texto, sem revisão independente ou reivindicação de originalidade.

## 1. Resultado incondicional

X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1] e zero fora. A_j(t)=sum_{d|t,d²<t} lambda(d) vezes log(t/d²) para j=1 e 1 para j=0. F_{j,Q}=sum_{(t,Q)=1} mu²(t) W(t) A_j(t). Fixe epsilon=1/100000, eta=epsilon/4. Uniformemente em 1<=Q<=n^epsilon, para todo n suficientemente grande,

    F_{1,Q}=2H+O(H exp(-c sqrt(log n))),
    F_{0,Q}=O(H exp(-c sqrt(log n))),

c>0 absoluto. Os modos não nulos e as caudas têm erro O(n^(1-eta)), incondicionalmente. Sob a entrada RH M_mu(y)<<y^(3/4) da etapa 64, o modo zero também tem economia suficiente para os mesmos enunciados com erro O(n^(1-eta)). Não se afirma RH.

## 2. Lema de fases para Möbius coprima

Ponha f_M=mu 1_{(.,M)=1}, g_M=1_{(.,M)=1}; convolução de Dirichlet f_M*g_M=epsilon_D (unidade). Para M<=n^(2epsilon), D>=n^(1-10epsilon), D<=n, J contido em [D,2D] interseção [1,n], n^(-6epsilon)<=|beta|<=n^(12epsilon), provamos

    sum_{u in J} f_M(u) exp(2pi i beta n²/u) << n^(199/200).

Com U=floor(n^(1/10)), separe f_s=f_M 1_{<=U} e f_l=f_M-f_s. Exatamente f_M=2 f_s-f_s*f_s*g_M+f_l*f_l*g_M, por expansão da identidade f_M*f_M*g_M=f_M. O termo 2f_s desaparece no intervalo. Este uso de Vaughan evita expandir f_M em inteiros M-smooth nas frequências não nulas.

Tipo I: fixe s,t<=U, expanda g_M(r) por e|rad(M) com mu(e), r=e v. Em v~D/(ste), a segunda derivada da fase beta n²/(ste v) é comparável a |beta|n²/(ste v³). O teste de van der Corput dá

    O(sqrt(|beta|) n/sqrt D + D^(3/2)/(sqrt(|beta|) n ste))
      = O(n^(1/2+11epsilon)).

Somar s,t,e custa O(n^(1/5+2epsilon)), logo O(n^(7/10+13epsilon)).

Tipo II: escreva u=p r, com coeficientes f_l(p) e (f_l*g_M)(r), ambos suportados em fatores >U e limitados em módulo por tau da variável. Em caixas diádicas P<=R (permute variáveis se necessário), PR~D, R>>n^(1/2-5epsilon). Use tau(j)<<j^(1/400); particione a menor variável em blocos L=floor(n^(1/20)). Cauchy–Schwarz na maior variável remove seu coeficiente. A fase entre p,q do bloco é beta n²(1/p-1/q)/r, com segunda derivada comparável a F |p-q|/R, F=|beta|n²/D² em [n^(-6epsilon),n^(32epsilon)]. Cortes de produto dão uma interseção de intervalos. Como 1<=|p-q|<=L, cada soma não diagonal é O(R[sqrt(F L/R)+1/sqrt(F R)]). A diagonal custa LR. O módulo de um bloco é portanto

    O(LR n^(1/200)[1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2)).

Os dois termos não diagonais são O(n^(-9/40+37epsilon/2)) e O(n^(-1/4+11epsilon/2)), menores que O(n^(-1/20)). Somar blocos (P>>U>>L) e caixas dá O(D n^(-1/50) log² n), menor que n^(199/200). Não é necessário supor multiplicatividade completa de Möbius.

Fontes efetivamente consultadas: Green–Tao, Quadratic uniformity of the Möbius function, Exemplo 1 p.1864 e Lema 4.1 p.1876, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . As três páginas relevantes foram conferidas visualmente. A versão coprima e os orçamentos acima são deduzidos aqui.

## 3. Expansão exata e Poisson

Reutilize a identidade da etapa 42: para t=dm, d<=n, mu²(t)lambda(d)=mu(d)mu²(m)1_{(d,m)=1}. Expanda a última indicadora em k|d,m e escreva d=k u,m=k v. Expanda mu²(v) em a²|v e a coprimalidade do cofator com M=kQ em e|rad(M). Os pesos ficam mu(a)mu(e) f_M(u), k livre de quadrados coprimo com Q, (a,M)=1; t=k² a² e u i, u<=U_k=n/k. Vale também para A0. Teste-se a expansão mesmo quando t não é coprimo com Q: as condições e a soma de mu(e) anulam os termos necessários.

Trunque k,a<=T=floor(n^epsilon) antes de expandir e. A cauda física tem suporte em inteiros divisíveis por algum s² com s>T, de cardinalidade O(H/T+n^(2/3)) (etapas 35, 42, 64). Por inteiro, a soma absoluta da expansão em d,k,a antes de e é O(tau(t)^3 log n), e tau(t)^3<<n^(epsilon/4) para t<=(n+1)². A cauda é O(n^(1-eta)). Defina Y=H/k², Z=X/k², b=a²e. Temos M<=n^(2epsilon), b<=n^(4epsilon), no máximo n^(4epsilon) escolhas k,a,e.

Poisson em i tem amplitude (Y/(bu)) ghat_u(hY/(bu)) e fase -h Z/(bu), com g_u(v)=w(v)log((X+Hv)/(k²u²)) ou w(v) para j=0. Duas integrações por partes, w=w'=0 nos extremos, dão cota absoluta O((bu/Y)(1+log(U_k/u))) para a soma dos modos não nulos em cada u; a cauda |h|>K recebe fator O(1/K). Para u<=n^(1-10epsilon), a soma por k,a,e é O(n^(1-14epsilon)log n); após as escolhas, O(n^(1-10epsilon)log n). Para |h|>n^(12epsilon), use U_k²/Y=O(n); o custo total é O(n^(1-4epsilon)log n). Ambos são O(n^(1-eta)).

Nos demais modos beta=-h/(k²b) obedece ao lema, pois k²b<=n^(6epsilon). O prefator Y/(bu) é O(n^(10epsilon)); o argumento de Fourier é O(n^(22epsilon)); ghat e sua primeira derivada em argumento são O(log n). Derivar em u o prefator, o log interno e o argumento custa 1/u, de modo que supremo e variação por bloco diádico são O(n^(32epsilon)log n). Somação parcial e lema dão, depois de somar k,a,e,h e blocos, O(n^(199/200+48epsilon)log² n), menor que O(n^(1-eta)). Não há uso de uma estimativa de fases com parâmetros fora da sua faixa.

## 4. Modo zero

A série de f_M é 1/zeta(s) prod_{p|M}(1-p^-s)^-1. A identidade f_M=mu*1_{M-smooth} usa todos os inteiros cujos primos dividem M. Da etapa 45 (ou separando p<=max(3,log(3M)) e os demais) temos

    sum_{r M-smooth}1/r << 1+log log(3M),
    sum_{r M-smooth}1/sqrt r <= exp(C sqrt(log(3M))).

Para y>=U_k>=n^(1-epsilon), divida a convolução em r<=sqrt y e r>sqrt y. Pela estimativa clássica de Mertens da região livre de zeros, a primeira parte é O(y exp(-c sqrt(log y))(1+log log(3M))); a segunda é O(y^(3/4)exp(C sqrt(log(3M)))). Como log M=O(log y), ambas juntas são O(y exp(-c' sqrt(log y))) uniformemente. Logo as caudas das séries de f_M(u)/u e f_M(u)log u/u são O(exp(-c'' sqrt(log n))), incluindo fatores de log absorvidos na constante. Seus valores em 1 são 0 e -M/phi(M), respectivamente. Isso justifica a derivação em s=1 e a truncagem.

Restaurar a>T só no modo zero custa O(H log³ n/T) pela soma trivial harmônica ponderada em u, sum_{e|rad M}1/e<=1+log M, e sum k^-2 convergente. A densidade em v restaurada é delta(M)=zeta(2)^(-1)prod_{p|M}p/(p+1). Com integral w=1, o modo zero por k para j=1 é

    2Y delta(M) M/phi(M)+O(Y exp(-c''' sqrt(log n))),

e para j=0 é apenas o erro. A integral do log físico é O(log n), absorvida pelas caudas. Restaurar k>T no termo principal custa O(H/T). A identidade de Euler da etapa 42 é

    zeta(2)^(-1) prod_{p|Q}(1-p^-2)^-1 prod_{p not dividing Q}(1+1/(p²-1))=1.

Logo o termo principal é exatamente 2H. Sob a entrada de RH M_mu(y)<<y^(3/4), a convolução inteira dá O(y^(3/4) exp(C sqrt(log(3M))))=O(y^(4/5)) para y>=U_k e n grande. As caudas então custam O(U_k^-1/5 log n), suficiente para O(n^(1-eta)) no modo zero, incluindo restaurações. A prova incondicional não usa esta hipótese.

## 5. Consequências para E_Q

Denote E^{sf}_Q=sum W(t) mu²(t) 1_{lambda(t)=1,(t,Q)=1} A_1(t), P=sum_{t primo}W(t)log t. Para Q admissível, os primos na janela não dividem Q. O dobramento ímpar dá F_{1,Q}=E^{sf}_Q+P exatamente. Assim

    E^{sf}_1-E^{sf}_Q=O(H exp(-c sqrt(log n))).

Em particular o setor livre de quadrados de paridade par com algum fator primo <=z=epsilon log n/2 tem soma ASSINADA abaixo de H/log^M n para todo M fixo, pois Q_z<=n^epsilon pelo TNP. Isto melhora a precisão da etapa 45 e não supõe que as parcelas individuais sejam pequenas.

Da etapa 64, C_Q^*=2H+O(H exp(-c sqrt(log n))) na faixa atual, e C_Q^*=E_Q^*+S_Q. A diferença S_Q-P é O(log n loglog n) por contagem de potências próprias da etapa 35. Logo

    E_Q^*-E^{sf}_Q=O(H exp(-c sqrt(log n))).

Esse é precisamente o cancelamento assinado do setor par NÃO livre de quadrados na soma corrigida (C_1(t)=A_1(t) para t livre de quadrados). Sob RH ambas as diferenças têm erro O(n^(1-eta)) pela etapa 64 e pelo presente resultado. Não se conclui cancelamento absoluto. Com o primorial acima, o orçamento da etapa 64 também dá R_Q=O(H/(log n loglog n)); para o E_Q original, E_Q-E^{sf}_Q=2(c_Q-1)H-R_Q-(S_Q-P)+erro exponencial. Nenhuma dessas estimativas limita E^{sf}_Q/H estritamente abaixo de 2. O núcleo remanescente é a contribuição assinada dos compostos livres de quadrados com fatores >z; a redução não fornece rugosidade n^c.

## 6. Testes realmente executados

quantitative_squarefree_test.js, corpo da função run executado no ambiente V8 antes de publicar o mesmo texto. SPF e divisores até 16384. 196608 identidades de Vaughan coprima, 65024 comparações conjuntas da expansão física para j=0,1 incluindo inteiros não coprimos, 13217 verificações da projeção ímpar, 508 verificações ponderadas em BigInt (cada uma compara os dois momentos), sete orçamentos de expoentes. Identidades não ponderadas em aritmética inteira exata na faixa, log substituído por peso aditivo p%13+1, não log real. Os testes não certificam as estimativas de somas exponenciais ou assintóticas. Não houve build remoto, merge, force, PR ou alteração de main por nossas operações.

## 7. Decisão e limites

Em vez de outro contramodelo agregado, fortalecer a restrição física a livres de quadrados na escala de contagem. Há ganho quantitativo sobre etapa 45 para uma faixa polinomial conservadora. Não há limiar efetivo, revisão independente, certificação Lean ou prova de originalidade. Nenhuma nova cota superior estrita para o setor par restante. Legendre e RH em aberto.
