# Etapa 183 — Assíntota sem suavização uniforme para módulos polinomiais

16/12/2026. HEAD inicial 5dba9f328cdca8a929f261b287b6a77a0431e479 (182), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (185 à frente, zero atrás). Relidas 34,35,181,182; guia privado v0.0.7 consultado. Decisão: eliminar a limitação Q fixo na nova assíntota, antes de refinar setores isolados. Nenhuma alegação de prioridade.

## 1. Teorema

Notação de 182: X real, n=sqrt X, 0<=h<=Cn, C fixo, A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²), A0 sem log, C_Q=zeta(2) prod_{p|Q}(1-p^-2). Para todo M>0, UNIFORMEMENTE em inteiros 1<=Q<=n^(1/30)=X^(1/60), inclusive escolhidos depois da janela,

    T_A = 2 C_Q h + O_{C,M}(h/log^M X + X^(97/200)),
    T_0 = O_{C,M}(h/log^M X + X^(97/200)),                  (1)

com somas sobre X<t<=X+h, (t,Q)=1. Sem RH. A faixa X^.49<=h<=C sqrt X da 182 fica preservada. Não há novo resultado de distribuição pontual de primos; o ganho é a uniformidade simultânea de módulos na escala subcrítica. A prova abaixo revisa a 182, sem extrapolar suas constantes dependentes de Q.

## 2. Fases recíprocas com filtro móvel

Fixe delta=kappa=1/30, U=floor(n^.1), L=floor(n^.08). Para c n^(-kappa)<=|beta|<=C' n^delta (c,C' fixos positivos), D entre n^(1-delta)/2 e n, J subintervalo de [D,2D] cap [1,n], vale, para qualquer epsilon'>0,

    sum_{d in J} lambda_Q(d)e(beta n²/d) <<_{c,C',epsilon'} n^(1-delta+epsilon'). (2)

Use lambda_Q=lambda*1_{b|rad Q}, lambda=mu*1_square. Escreva d=b a² m, b|rad Q. As caudas a>n^delta custam O(n^(1-delta) sum_{b|rad Q}1/b + sqrt n tau(Q)); basta sum_{b|Q}1/b<=1+log Q e tau(Q)=O_eta(Q^eta) para qualquer eta>0 (cota divisora elementar). Para o restante, m~Y=D/(b a²)>>n^(1-3delta-kappa)=n^(13/15). Em particular m>U². Use a identidade exata de Vaughan mu=2mu_s-mu_s*mu_s*1+mu_l*mu_l*1 (mu_s=mu1_{<=U}, mu_l=mu1_{>U}); o termo curto desaparece. O sinal menos decorre de mu*1=delta_1.

Tipo I, m=st r, s,t<=U: o teste da segunda derivada em r dá

    |sum_r e(beta n²/(b a² st r))| << sqrt(|beta|) n/sqrt D
                    + D^(3/2)/(sqrt(|beta|) n b a² st)
                << n^(.5+delta).

Na última desigualdade o segundo termo usa beta>=c n^-kappa, D<=n e b a² st>=1. Somar a,s,t e b custa O(n^(23/30) tau(Q)), absorvido em (2).

Tipo II: mu_l(u)(mu_l*1)(v); ambos >U, coeficientes O(n^.001) por cota divisora. Divida em caixas diádicas com tamanhos P<=R, PR~Y (trocar as funções dos índices não muda as cotas); R>>n^(13/30), P>>U. Divida P em blocos de comprimento <=L. Cauchy-Schwarz no índice longo r, expansão do quadrado; para p!=q no mesmo bloco, Delta=|p-q|, a fase beta n²(1/p-1/q)/(b a² r) tem |f''| comparável a F Delta/R, F=|beta| b a² n²/D². Aqui n^-kappa << F << n^(5delta+kappa)=n^(1/5). As restrições de produto em p e q intersectam intervalos em r, logo a cota vale uniformemente em J. Por van der Corput,

    |corr(p,q)|/R << sqrt(F L/R)+1/sqrt(F R).

Diagonal O(LR); Cauchy-Schwarz, inclusive bloco final incompleto, dá O(L R n^.002 [1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2)). Há O(P/L) blocos. Os expoentes superiores das três parcelas são -2/25, -23/300, -1/5. Assim a economia da caixa é pelo menos 23/600-1/500=109/3000>delta (margem 9/3000). Somar PR~D/(b a²) em a,b e caixas custa apenas logaritmos: sum_a a^-2 finita, sum_b 1/b<=1+log Q. A cauda a>n^delta fixa o expoente de (2) com perda arbitrariamente pequena. Não se assume distribuição de primos.

## 3. Discrepância e modo zero uniformes

Para e|rad Q, T=X ou X+h, 1<=k<=floor(n^delta), beta=kT/(eX) está na faixa de (2), pois e<=n^kappa. Nas somas sem sinal com (d,Q)=1, inclusão-exclusão em b|rad Q e d=bj dá pelo teste da segunda derivada a cota O(n^(.5+delta) tau(Q)) por caixa: o segundo termo é D^(3/2)/(sqrt(|beta|) n b). Assim os indicadores (1_(d,Q)=1 +/- lambda_Q(d))/2 têm somas exponenciais da ordem (2). Erdős–Turán em qualquer prefixo de n^(1-delta)<d<=n, seguido de integração em superníveis da parte fracionária, dá erro O(n^(1-delta+epsilon')) (renomeando epsilon' para absorver logaritmos). A diferença entre os dois extremos elimina a meia unidade. Para d<=n^(1-delta), use cota trivial 1 para diferença de partes fracionárias. Soma parcial com log(X/d²) custa O(log n). A inclusão-exclusão em e custa tau(Q)=n^o(1), absorvida, junto aos logaritmos, na folga 0.97-(1-delta)=1/300. O erro total é O_C(n^.97), uniforme em Q.

Congele o corte d<=n e log(t/d²) como em 182: há O_C(1) divisores possíveis na banda n<d<sqrt(X+h), cada um com O_C(1) múltiplos; erro O_C(1) para A0 e O_C(1/n) para A. Trocar log(t/d²) por log(X/d²) no restante custa O_C(log n) pela contagem sem sinais. A parte linear dos pisos é h rho_Q/d, rho_Q=phi(Q)/Q. As duas fórmulas de 182 antes do modo zero são portanto uniformes.

Para y>=n, b|rad Q implica y/b>=y^(1-kappa). A estimativa clássica de Mertens convoluída com quadrados dá sum_{m<=v}lambda(m)<<v exp(-c0 sqrt(log v)). Logo

    |sum_{d<=y}lambda_Q(d)| << y exp(-c0 sqrt((1-kappa)log y)) (1+log Q).

Como log Q<=kappa log y, obtém-se uma cota de mesma forma com constante absoluta c1>0. Soma parcial desde n até infinito dá caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d O_M(log^-M n) uniformes, inclusive após multiplicar por log X (escolher M maior). Para cada Q finito a série F_Q(s)=zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s) tem F_Q(1)=0 e rho_Q F'_Q(1)=C_Q; a passagem ao ponto 1 é justificada pela convergência acima (ou pelo argumento fixo de 34 para cada Q). Não se precisa de uma região livre de zeros uniforme de caracteres de Dirichlet: os filtros são convoluções finitas da MESMA função. Isso prova (1).

## 4. Consequência real para E_Q e quadrados próprios

Exclua os O_C(1) quadrados da janela, custo uniforme O(n^eta) para qualquer eta>0 pelo limite divisor (com log absorvido). A identidade da 35 sobre não quadrados dá E_Q+S_Q+R_Q=T_A nessas condições. Para h>=n^.98, a demonstração da cota de R_Q da 182 retém uniformidade em Q: para a<=log^4 n o termo primo é <=(200/49+o(1)) h/a², por Brun-Titchmarsh, e mantemos (a,Q)=1. As caudas, contadas por representações, custam O_C((h/log^4 n+n^(2/3))log n+log^6 n)=o(h/(log n loglog n)). Logo

    R_Q/h <= (200/49+o(1))(C_Q-1)+o(1/(log n loglog n)).

O coeficiente 200/49 não é novo (182); explicita-se aqui a escala relativa e a uniformidade. Para Q_*(n) maior primorial <=n^kappa, pelo argumento de produto de Euler da 82, C_Q*-1~1/(kappa log n loglog n). A massa de primos S_Q* difere de sum_{X<p<=X+h}log p apenas por O_C(log² n), pois todos os primos físicos excedem Q e potências próprias (inclusive quadrados) têm O_C(1) bases por expoente. Tomando M>3 em (1), concluímos

    E_Q*/h = 2 - (1/h) sum_{X<p<=X+h}log p
                 + O(1/(log n loglog n)),                 (3)

uniformemente em toda a faixa n^.98<=h<=Cn. Para a janela aberta de Legendre, use h=2n+1 e elimine o quadrado final; a mesma identidade vale. Isto permite módulo móvel diretamente na rota sem suavização; não é uma cota superior estrita abaixo de 2. Se não houver primo, E_Q*/h=2+O(1/(log n loglog n)), e pela positividade de S e R a cota de E_Q* isolada dá apenas 2+o(1), não a margem estrita. Uma estimativa limsup E_Q*/h<2 uniforme provaria existência de primos nessas janelas suficientemente grandes. Não foi obtida. Nenhum limiar efetivo.

## 5. Evidência e referências

Fontes conferidas visualmente nesta rodada: Green–Tao, Quadratic uniformity of the Möbius function (2008), Lema 4.1 p.1876, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Erdős–Turán (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf . Reutilizadas as entradas clássicas de Mertens e Brun–Titchmarsh da 182, não nova prova dessas entradas. Busca encontrou ainda Sun, Nonlinear exponential twists of the Liouville function (2011), DOI 10.2478/s11533-010-0092-6, fase de raiz e Vaughan; não se estabelece novidade global pela diferença de fase.

Código mobile_sharp_centered_183.js: corpo run executado duas vezes em V8, resultados idênticos:
{"convolution":393216,"floorChecks":34142,"windows":1536,"parity":11682,"budgets":379701,"minSavingUnits":218,"coarseSavingUnits":218,"scale":6000}
Convolução e pisos exatos com janelas em quartos de inteiros; paridade com pesos aditivos inteiros, não logaritmos físicos. A malha de expoentes (unidades 1/6000) testa as desigualdades em pontos discretos e o orçamento extremo racional; a prova contínua vem das cotas acima. Os Q dos testes finitos são deliberadamente mais amplos que a faixa assintótica. Não são testes da assíntota, de distribuição dos primos, nem certificação Lean. Decisão: focar agora em obter margem unilateral para E_Q* ou obstrução a ela, com módulo móvel justificado; não declarar a conjectura provada. Sem revisão externa, prioridade confirmada, força, merge, PR upstream, build remoto solicitado ou despesa externa. Legendre e RH em aberto.
