# Etapa 185 — Corte físico dos divisores do módulo e primorial superpolinomial

16/12/2026. HEAD inicial 489cd19f91965532a131852c81ad551871765e88 (184), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (187 à frente, 0 atrás). Relidas 34,35,43,45,82,146,181,184; guia 0.0.7 consultado. Decisão: atacar a restrição no TAMANHO do módulo, que impede reduzir a ordem do orçamento de quadrados próprios na assíntota conjunta. Não reivindicar novidade mundial.

## 1. Resultado em texto

Notação: X=n² real, 0<=h<=Cn, C fixo, Q inteiro positivo, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²), A0 sem log, T_A e T_0 somados em X<t<=X+h, (t,Q)=1. C_Q=zeta(2)prod_{p|Q}(1-p^-2). Ponha v(Q)=2^omega(Q)=tau(rad Q). Para todo M,eps>0, uniformemente para v(Q)<=n^(1/4), SEM restrição direta sobre o tamanho de Q, vale

    T_A = 2 C_Q h + O_{C,M,eps}(h/log^M X + v(Q)^2 X^(13/28+eps)),
    T_0 = O_{C,M,eps}(h/log^M X + v(Q)^2 X^(13/28+eps)).       (1)

Em particular, para Q<=X^B com B fixo arbitrário, v(Q)=X^o(1) uniformemente e recuperamos a assíntota para h>=X^(13/28+eta), eta>0 fixo (se a faixa for não vazia). Mais importante: escolha z=(log n loglog n)/40, Q_z=prod_{p<=z}p. Este módulo é SUPERPOLINOMIAL em n. Para X^(97/200)<=h<=C sqrt X obtemos

    R_{Q_z}/h = O(1/(log n (loglog n)^2)),
    E_{Q_z}/h = 2 - (1/h)sum_{X<p<=X+h}log p
                        + O(1/(log n (loglog n)^2)).          (2)

Aqui E e R se referem à decomposição exata da etapa 35 sobre não quadrados, sem suavização. O ganho é uma ordem logarítmica no erro da relação pontual conjunta. Não é uma margem estrita E/h<2. As etapas 82 e 146 tratam o orçamento de R, inclusive módulos arbitrários no majorante de R sozinho; não garantiam a assíntota conjunta T_A com o primorial acima. Não contrariamos a otimalidade de C_Q-1 para módulos polinomiais da 82.

## 2. Lema exponencial com custo explícito

Fixe delta=1/14, U=L=floor(n^(1/7)), K=floor(n^delta). Para c n^-delta<=|beta|<=C' n^delta e J subintervalo de [D,2D] cap [1,n], n^(1-delta)/2<=D<=n, afirmamos

    sum_{d in J} lambda_Q(d)e(beta n²/d) <<_{c,C',eps} v(Q) n^(13/14+eps).   (3)

Escreva lambda_Q=lambda*1_{b|rad Q}, lambda=mu*1_square. Descarte b>n^delta na primeira convolução: para b|rad Q, o custo absoluto é <=floor(n/b), logo <=v(Q)n^(1-delta). Para b<=n^delta e a>n^delta na segunda convolução, conte os m com b a² m<=n; custo <=sum_b (n/b)sum_{a>n^delta}a^-2 <<v(Q)n^(1-delta). Não use a fase para esses divisores grandes.

Nos demais termos d=b a² m, m~Y=D/(ba²)>>n^(1-4delta)=n^(5/7). A identidade simétrica de Vaughan mu=2mu_s-mu_s*mu_s*1+mu_l*mu_l*1, mu_s=mu 1_{<=U}, mu_l=mu1_{>U}, é exata pela identidade mu*1=delta_1. O termo curto desaparece.

Tipo I: m=str, s,t<=U. Pelo teste da segunda derivada, cota por a,b,s,t:

    sqrt(|beta|)n/sqrt D + D^(3/2)/(sqrt(|beta|) n b a² st)
      << n^(1/2+delta).

Somar a<=n^delta e s,t<=U custa n^(1/2+2delta+2/7)=n^(13/14), vezes v(Q).

Tipo II: ambos os fatores >U, coeficientes O_eta(n^eta) por cota divisora. Reutilize a derivação ponderada de 184, em caixas P<=R, PR~D/(ba²), blocos no fator curto de tamanho <=L (P>>U e L=U, logo O(P/L) blocos inclusive último). Escreva F=|beta|ba²n²/D². Para p!=q, Delta=|p-q|<=L, a fase beta n²(1/p-1/q)/(ba²r) tem segunda derivada comparável a F Delta/R; o corte de produto restringe r a intervalo. Cauchy-Schwarz no fator longo e segunda derivada dão custo da caixa

    << n^(2eta) PR [L^-1/2+(FL/R)^(1/4)+(FR)^(-1/4)].

Use R>>sqrt(D/(ba²)), F<<n^(2+delta)ba²/D² e F>>n^-delta. As parcelas antes de somar a,b são respectivamente

    D/(ba²) n^(-1/14),
    n^(1/2+delta/4+1/28) D^(3/8) b^(-5/8) a^(-5/4),
    n^(delta/4) D^(7/8) b^(-7/8) a^(-7/4).

As somas em a convergem; em b|rad Q custam no máximo v(Q). D<=n dá expoentes 13/14, 13/14, 25/28, respectivamente. Igualdade nos endpoints é permitida por eps arbitrário, que absorve n^(2eta) e logaritmos (eta escolhido menor que eps/4). Isso prova (3). Para a soma sem sinal 1_{(d,Q)=1}, expanda em b|rad Q com mu(b); b>n^delta tem a mesma cauda física, b<=n^delta use a segunda derivada em d=bj (cota n^(1/2+delta) por b). Obtemos (3) também para as duas classes de sinal pela meia-soma/diferença.

## 3. O segundo corte físico, na transferência para pisos

Congele d<=n e o log em log(X/d²) como em 184: O_C(log n) (banda nova O_C(1) divisores e O_C(1) múltiplos por divisor; na antiga, h/X vezes O(h log n+n) pares). Ponha w(d)=1 ou log(X/d²). Temos a expansão exata da soma congelada

    sum_{e|rad Q}mu(e) sum_{d<=n}lambda_Q(d) w(d)
                 [floor((X+h)/(ed))-floor(X/(ed))].

Para e<=n^delta e k<=K, beta=kT/(eX), T=X ou X+h, está na faixa de (3). Erdős–Turán para as duas classes de sinal em prefixos da faixa longa d>n^(1-delta), seguido de integração dos superníveis da parte fracionária, dá erro de pisos O(v(Q)n^(13/14+eps)) por e, absorvendo logaritmos por nova perda eps. A faixa curta tem erro trivial O(n^(13/14)log n). A subtração dos extremos cancela as meias unidades, sem excluir fases inteiras. Soma parcial no peso w custa O(log n). Somar e custa v(Q)^2 no total.

Para e>n^delta, NÃO aplique lema de fases. A soma física absoluta é no máximo

    (h/e+1) max_{X<t<=X+h} tau(t) max_{d<=n}|w(d)|
         <<_{C,eps} n^(13/14+eps),

pois cada t é múltiplo de e e admite no máximo tau(t) divisores d (cada d determina j=t/(ed)). Se a janela é vazia, a soma é zero. A parcela linear que se retira para este e custa no máximo (h/e)sum_{d<=n}|w(d)|/d << n^(13/14)log² n. Somar sobre e grandes custa v(Q), não v(Q)^2. Portanto o erro de todos os pisos é O(v(Q)^2 n^(13/14+eps)), e o modo zero é exatamente

    h rho_Q sum_{d<=n} lambda_Q(d) w(d)/d, rho_Q=phi(Q)/Q.

Este é o ponto novo: não se exige beta>=1/Q para os divisores e grandes; eles são tratados no espaço físico, e o tamanho de Q em si deixa de importar.

## 4. Modo zero uniforme sem hipótese no tamanho de Q

Da estimativa clássica de Mertens convoluída com quadrados, |sum_{m<=y}lambda(m)| << y exp(-c sqrt(log y)). Para y>=n, na convolução lambda_Q=lambda*1_{b|rad Q}, separe b<=sqrt y e sqrt y<b<=y (b>y não contribui). A primeira faixa custa

    << y exp(-c' sqrt(log y)) sum_{b<=sqrt y}1/b
    << y exp(-c'' sqrt(log y)).

A segunda faixa custa <=sqrt(y) v(Q)<=y^(3/4). Assim o erro de Mertens para lambda_Q tem a mesma forma uniformemente para y>=n e v(Q)<=n^(1/4), sem estimar log Q. Soma parcial em y>=n dá caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d menores que toda potência inversa de log n. Para cada Q finito, a série F_Q(s)=zeta(2s)/zeta(s)prod_{p|Q}(1+p^-s) tem F_Q(1)=0, rho_Q F'_Q(1)=C_Q. As caudas justificam a avaliação em s=1, uniformemente; o fator log X absorve-se escolhendo M maior. O modo zero é 2C_Q h no caso log e 0 sem log, com erro O_M(h/log^M X). Isso prova (1) ao renomear eps. Não há hipótese sobre zeros não triviais.

## 5. Consequência para o orçamento de quadrados e E

Pelo TNP, pi(z)~z/log z=(1/40+o(1))log n. Assim v(Q_z)^2=n^(log 2/20+o(1)); 13/14+log 2/20<0.97. Para eps=1/1000 em (1), ainda sobra margem em potência de n, uniformemente h>=n^0.97. O TNP também dá log Q_z~z (portanto Q_z supera n^B para todo B fixo) e C_{Q_z}-1~1/(z log z)~40/(log n (loglog n)^2), pela soma parcial de pi como na 82.

Para R_Q, a cota física de 184 vale sem restrição sobre Q: com a<=T=floor(log^4 n), Brun–Titchmarsh módulo 1 dá soma sobre m primo <=(4/0.97+o(1))h/a², pois log(h/a²)>=(0.97-o(1))log n e log m<=2log n+O(1). Conserve (a,Q)=1; retirar (m,Q)=1 só aumenta a soma. Potências próprias de m custam O_C(T log² n): por expoente e>=2 há O_C(1) bases, inclusive a>=1, pois h<=Cn. Para a>T, até n^(2/3), conte representações h/a²+1; acima fixe m=O(n^(2/3)) e conte a em intervalo de comprimento O_C(1). O peso é O(log n), logo as duas caudas custam O_C((h/T+n^(2/3))log n+T log² n)=o(h/(log n(loglog n)^2)). Isso dá

    0<=R_{Q_z}/h <= (16000/97+o(1))/(log n(loglog n)^2).

Retire os O_C(1) quadrados físicos da soma total com custo n^eps (tau(t)log t). Dobramento em não quadrados: (1+lambda(t))A0(t)=0, 1_{lambda(t)=-1}A(t)=sum_{a²|t}Lambda(t/a²). Logo T_A sem quadrados = E_Q+S_Q+R_Q, com S_Q=sum Lambda(t) sobre não quadrados e (t,Q)=1. Todos os primos físicos p>X excedem z e portanto NÃO dividem Q_z, apesar de Q_z>X. As potências próprias restantes contribuem O_C(log² n), por contagem de bases. Use M>3 em (1) para concluir (2). Se não há primo, E/h=2+O(1/(log n(loglog n)^2)); não obtemos margem abaixo de 2. Para h~2n, pode-se substituir 4/0.97 por 4+o(1), mas não reivindicamos a melhor constante. Ganho de ordem, não prova de Legendre. A extensão de R em relação ao orçamento polinomial decorre de permitir filtro maior simultaneamente a T_A, não de nova estimativa de primos.

## 6. Evidência

Fontes consultadas nesta rodada: Graham–Kolesnik, Van der Corput's Method of Exponential Sums, teorema 2.2 p.8 (inspeção visual), https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Montgomery–Vaughan, The large sieve (1973), teorema 2 p.121 (inspeção visual), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Lee–Leong, New explicit bounds for Mertens function and the reciprocal of the Riemann zeta-function, https://arxiv.org/abs/2208.06141 (resumo consultado; usamos somente a forma clássica); Erdős–Turán 1948, desigualdade de discrepância reutilizada de 184. Liu–Wu–Yang, https://arxiv.org/abs/2109.01382, lema 2.1 visualmente conferido: antecedente importante para estimativas de somas recíprocas; Moses, https://arxiv.org/abs/2211.13215, antecedente para somas parciais de Liouville sobre divisores. Não se fez auditoria exaustiva de prioridade, nem se afirma que a técnica seja inédita.

Código cardinality_filter_185.js: corpo run executado duas vezes em V8 com saída idêntica:

    {"conv":1048576,"unsigned":1048576,"windows":12288,"perE":314928,"tail":867984,"fold":4032,"budgets":729,"scale":896,"target":832,"maxima":[832,832,800]}

Testes inteiros: convolução assinada e filtro sem sinal (256 subconjuntos de oito primos, incluindo primos grandes); pisos e corte físico em janelas de extremos em quartos de inteiros, peso sintético inteiro em d; dobramento de paridade para não quadrados com peso aditivo inteiro substituindo log p; orçamento de expoentes em escala 896, incluindo o limite racional log 2<7/10. Os divisores e produtos nos testes são inteiros exatamente representáveis em JavaScript Number. Os testes não provam o cancelamento analítico, TNP, a assíntota ou distribuição de primos. Sem revisão independente, Lean integral, limiar efetivo ou prioridade científica estabelecida. Não alterar main, não fazer force/merge/PR upstream ou solicitar build remoto. Legendre/RH em aberto.
