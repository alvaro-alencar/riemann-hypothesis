# Etapa 184 — Agregação ponderada Tipo II e escala X^(7/15+epsilon)

16/12/2026. HEAD inicial 7bb2595d58b779e22eec860a908321967693a4c8 (183), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (186 à frente, zero atrás). Relidas 34,35,182,183; guia privado 0.0.7 consultado. Resultado em texto, incondicional, sem alegação de prioridade.

## 1. Enunciado

Mesma notação da 183: n=sqrt X, 0<=h<=Cn, C fixo; 1<=Q<=n^(1/30), lambda_Q=lambda 1_(.,Q)=1, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²), A0 sem log, C_Q=zeta(2)prod_{p|Q}(1-p^-2). Para todo M,epsilon>0,

    T_A = 2 C_Q h + O_{C,M,epsilon}(h/log^M X + X^(7/15+epsilon)),
    T_0 = O_{C,M,epsilon}(h/log^M X + X^(7/15+epsilon)).        (1)

Uniforme em X,h,Q, inclusive Q móvel. Em particular, h>=X^(47/100) até C sqrt X dá assíntota uniforme (escolher epsilon=1/600). Melhora o erro X^.485 e o domínio h>=X^.49 de 183. O resultado diz respeito à soma divisora, NÃO à massa de primos. A novidade interna do argumento é somar o custo Tipo II mantendo os fatores a,b da convolução e o comprimento D, antes de majorá-los.

## 2. Lema de fases

Ponha delta=1/15, kappa=1/30, u=29/200, ell=7/50, U=floor(n^u), L=floor(n^ell). Para c n^(-kappa)<=|beta|<=C' n^delta, c,C' fixos, n^(1-delta)/2<=D<=n, J subintervalo de [D,2D] interseção [1,n], provamos para todo epsilon>0

    |sum_{d in J} lambda_Q(d) e(beta n²/d)| << n^(1-delta+epsilon). (2)

As constantes dependem de c,C',epsilon, não de Q. Retome lambda_Q=lambda*1_{b|rad Q}, lambda=mu*1_square. Escreva d=b a² m. A cauda a>n^delta custa O(n^(1-delta)sum_{b|rad Q}1/b+sqrt(n)tau(Q)), absorvida por (2). No restante m~Y=D/(b a²)>>n^(1-3delta-kappa)=n^(23/30). Logo m>U² para n grande. A identidade exata mu=2mu_s-mu_s*mu_s*1+mu_l*mu_l*1 usa mu_s=mu1_{<=U}, mu_l=mu1_{>U}, e mu*1=delta_1 (sinal menos). O primeiro termo desaparece.

Tipo I: m=st r, s,t<=U. Pelo teste da segunda derivada em r~D/(b a² st),

    |sum_r e(beta n²/(b a² st r))| << sqrt(|beta|) n/sqrt D
                   + D^(3/2)/(sqrt(|beta|) n b a² st)
                << n^(1/2+delta).

A segunda parcela usa kappa/2<=delta, D<=n. Somando a,s,t,b dá O(tau(Q) n^(1/2+2delta+2u))=O(tau(Q)n^(277/300)), menor que o alvo 14/15=280/300. A faixa curta de m não é usada.

Tipo II: os dois índices >U, coeficientes O_eta(n^eta) pela cota divisora. Em caixas diádicas, tamanhos P<=R, PR~D/(b a²); trocar índices não muda as cotas. Temos P>>U, R>>sqrt(Y), L<P para n grande. Divida P em blocos <=L e aplique Cauchy-Schwarz em r~R, inclusive último bloco incompleto. Para p!=q no mesmo bloco, Delta=|p-q|, a fase beta n²(1/p-1/q)/(b a² r) tem |f''| comparável a F Delta/R, F=|beta| b a² n²/D². Isto segue de PR~D/(b a²); os cortes de produto intersectam intervalos no índice longo. O teste de segunda derivada dá

    |corr(p,q)|/R << sqrt(F L/R)+1/sqrt(F R).

Diagonal O(LR), somar O(P/L) blocos e usar sqrt(x+y+z)<=sqrt x+sqrt y+sqrt z. O custo TOTAL da caixa, antes de somar em a,b, é

    << n^(2eta) PR [L^(-1/2)+(F L/R)^(1/4)+(F R)^(-1/4)].  (3)

Não substitua F pelo máximo global e R pelo mínimo global em (3). Use R>>sqrt(D/(b a²)), F<=C' n^(delta+2) b a²/D², F>>n^-kappa (D<=n, a,b>=1). As três parcelas, omitindo n^(2eta), ficam respectivamente

    << D/(b a²) n^(-ell/2),
    << n^(1/2+delta/4+ell/4) D^(3/8) b^(-5/8) a^(-5/4),
    << n^(kappa/4) D^(7/8) b^(-7/8) a^(-7/4).

Em particular as três somas em a convergem (potências 2,5/4,7/4); a soma em b|rad Q é <=tau(Q), não há custo n^delta. Com D<=n, o expoente máximo de n nas três parcelas é

    1-ell/2=93/100,
    7/8+delta/4+ell/4=139/150,
    7/8+kappa/4=53/60.

Todos estritamente menores que 14/15, a menor margem é 1/300. Escolher eta suficientemente pequeno, absorver tau(Q)=n^o(1) e O(log² n) caixas. A cauda de a fixa o alvo de (2) com perda arbitrariamente pequena. Os expoentes não são inferidos de testes em malha; resultam das desigualdades monótonas anteriores. A 183 majorava F e R separadamente ANTES de agregar a,b, perdendo o ganho das potências negativas.

## 3. Transferência e termos zero

Para e|rad Q e T=X ou X+h, k<=K=floor(n^delta), a fase {T/(ed)} tem beta=kT/(eX) dentro da faixa de (2). Na versão não assinada, inclusão-exclusão em b|rad Q e d=bj, seguida da segunda derivada, dá O(n^(1/2+delta)tau(Q)) por caixa. Logo os indicadores (1_(d,Q)=1 +/- lambda_Q(d))/2 têm a mesma cota (2) após renomear epsilon. Erdős–Turán nos prefixos de n^(1-delta)<d<=n dá discrepância O(n^(1-delta+epsilon)) após logaritmos e termo n/K. Integrar superníveis de {T/(ed)} e subtrair os extremos elimina a meia unidade mesmo em fases inteiras. Soma parcial com log(X/d²) e inclusão-exclusão em e custam log n e tau(Q), absorvíveis por nova perda epsilon. d<=n^(1-delta) custa O(n^(1-delta)log n) trivialmente. Assim a contribuição dos pisos não lineares é O(n^(14/15+epsilon)).

A congelação de d<sqrt(t) para d<=n e log(t/d²) para log(X/d²) custa O_C(log n) como demonstrado em 182–183: O_C(1) divisores na banda nova e O_C(1) múltiplos por divisor; na banda antiga erro por par <=h/X, número de pares O(h log n+n). O modo zero é h rho_Q sum_{d<=n} lambda_Q(d)/d com peso 1 ou log(X/d²), rho_Q=phi(Q)/Q. A prova de 183 aplica-se sem mudança: Mertens clássico convoluído com quadrados e b|rad Q dá para y>=n cota O(y exp(-c sqrt(log y))) uniforme, pois Q<=n^kappa<=y^kappa. Soma parcial dá caudas menores que toda potência inversa de log n. F_Q(s)=zeta(2s)/zeta(s)prod_{p|Q}(1+p^-s), F_Q(1)=0, rho_Q F'_Q(1)=C_Q. Portanto o modo zero de T_A é 2C_Q h+O_M(h/log^M X), de T_0 é O_M(h/log^M X). Renomear epsilon ao passar de n a X prova (1). Não há uniformidade reivindicada para Q>X^(1/60) ou h>C sqrt X.

## 4. E_Q e quadrados próprios

Exclua os O_C(1) quadrados da janela (peso O(n^eta) para qualquer eta>0), use o dobramento exato de 35: T_A=E_Q+S_Q+R_Q sobre não quadrados. Para h>=n^(47/50), a cota Brun–Titchmarsh de 183 conserva uniformidade em Q: a<=log^4 n dá para m primo soma de log m <=(200/47+o(1))h/a², pois log(h/a²)>=(47/50-o(1))log n; m potência própria custa O_C(log² n) por a. Caudas a>log^4 n contadas por representações: até n^(2/3) conte h/a²+1, acima fixe m=O(n^(2/3)), com O_C(1) escolhas de a. A cauda ponderada é O_C((h/log^4 n+n^(2/3))log n+log^6 n)=o(h/(log n loglog n)). Assim

    0<=R_Q/h <= (200/47+o(1))(C_Q-1)+o(1/(log n loglog n)).

O coeficiente piora em relação à 183 por se permitir intervalos menores; não é melhoria na escala original de 146. Para Q_* maior primorial <=n^kappa, C_Q*-1~1/(kappa log n loglog n), conforme 82. Todos os primos físicos excedem Q, potências próprias custam O_C(log² n). Segue, escolhendo epsilon=1/600, M>3,

    E_Q*/h = 2 - (1/h) sum_{X<p<=X+h}log p + O(1/(log n loglog n)).

Agora na faixa X^.47<=h<=C sqrt X. Nenhuma margem uniforme estrita abaixo de 2; uma lacuna continuaria compatível com E_Q*/h=2+o(1). Não é prova de Legendre ou RH.

## 5. Fontes e testes

Conferidos visualmente nesta rodada: Green–Tao, Quadratic uniformity of the Möbius function (2008), Lema 4.1 p.1876, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . A abertura do PDF de Erdős–Turán (1948), https://users.renyi.hu/~p_erdos/1948-02.pdf , falhou nesta rodada também no espelho combinatorica.hu; conferido o enunciado da desigualdade na busca indexada de https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf (Teorema F.3). Mertens e Brun–Titchmarsh reutilizados como na 183, sem nova auditoria dessas entradas.

Código weighted_type_ii_184.js, corpo run executado em V8 nesta rodada, repetido com saídas idênticas (também antes da publicação):

    {"budgets":4851,"scale":48000,"target":44800,"typeI":44320,"maxima":[44640,44480,42400],"derivatives":55834,"vaughan":20480,"mobile":262144}

Orçamentos exatos em unidades 1/48000, incluindo os 4851 pontos da malha de expoentes de D,a,b; máximos alcançados nos extremos indicados no texto. Comparações racionais da segunda derivada em BigInt para caixas inteiras idealizadas com PR=D/(b a²) e p,q,r nos respectivos intervalos diádicos. Identidade de Vaughan para m<=4096 e cinco cortes; filtro móvel com todos Q<=64 e m<=4096. Os testes são finitos, não validam cancelamento assintótico, contagens de primos ou as entradas analíticas. Nenhuma certificação Lean ou auditoria externa. Prioridade não estabelecida.

Decisão: aproveitar a estrutura de agregação da convolução, em vez de calibrar mais uma constante do setor rugoso. O ganho é uma ampliação em potência da faixa de validade do teorema candidato ao artigo. Mantida a questão central: E_Q assinado. Não foi demonstrada otimalidade, limiar efetivo ou melhora global de E_Q/H<2. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
