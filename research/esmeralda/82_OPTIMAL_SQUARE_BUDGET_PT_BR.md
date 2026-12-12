# Etapa 82 — Orçamento ótimo dos quadrados próprios sob módulo polinomial

12/12/2026. HEAD lido: 0ac8bc243b95d16689b028e63123d23113a219cd. Lidas 35,38,51,53–54,58,64–65,67–68,77,80–81. Mudança deliberada: em vez de mais marginais assinadas pequenas, quantificar a escala mínima REAL do termo positivo R_Q, inclusive quando Q é escolhido depois da janela. A etapa 81 não resolve o setor invisível aos divisores pequenos; esta etapa não presume que o resolva. O resultado abaixo é independente dos lemas internos 65 e 77 e de RH. Não é prova de Legendre ou RH.

## 1. Enunciado

Sejam X=n², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H na janela aberta; W=0 fora. Use R_Q=sum_{a>=2,(a,Q)=1} sum_{m>=1,(m,Q)=1} Lambda(m) W(a²m) da etapa 35 e C_Q=zeta(2) prod_{p|Q}(1-p^-2). Fixe 0<delta<=1/10000. Seja Q_*(n) o maior primorial (produto dos primeiros k primos) <=n^delta. Então:

    min_{Q<=n^delta}(C_Q-1)=C_{Q_*}-1 ~ 1/(delta log n log log n),        (1)
    0<=min_{Q<=n^delta} R_Q(n)/H <= R_{Q_*}(n)/H
                    <= (4+o(1))/(delta log n log log n)               (2)

pontualmente, em TODAS as janelas. Além disso, fora de O_delta(N (log log N)^4/log N) bases N<=n<2N,

    min_{Q<=n^delta} R_Q(n)/H ~ R_{Q_*}(n)/H
                           ~ 1/(delta log n log log n).              (3)

O o(1) é uniforme nas bases fora desse conjunto, e o mínimo inclui módulos escolhidos adaptativamente. Não afirmamos que Q_* minimize exatamente R_Q, apenas C_Q. A etapa 64 dava O(H/(log n log log n)) para um primorial conservador, e a etapa 53 controlava erro absoluto em média, grande demais para distinguir a escala aqui. A etapa 35 dava constante 4 para Q fixo, não a constante relativa na escala móvel. Aqui identificamos o piso assintótico e a constante pontual 4 do majorante móvel.

## 2. Otimização exata do produto de Euler

Escreva os fatores distintos de Q como q_1<...<q_r, e os primos consecutivos como p_i. Temos q_i>=p_i, prod_{i<=r} p_i<=rad(Q)<=Q, portanto r<=k(n). Cada fator 1-q_i^-2 >= 1-p_i^-2; acrescentar os demais fatores até k diminui ainda mais o produto. Logo C_Q>=C_{Q_*}, com igualdade para Q_*. Pelo TNP na forma theta(x)~x e p_{k+1}/p_k->1, a desigualdade theta(p_k)<=delta log n<theta(p_{k+1}) implica p_k~delta log n. Por soma parcial de pi(x)~x/log x,

    sum_{p>z} p^-2 ~ 1/(z log z).

De fato a expressão é -pi(z)/z²+2 integral_z^infinito pi(t)t^-3 dt, e a integral é ~1/(z log z). O log do produto residual prod_{p>z}(1-p^-2)^-1 é sum_{p>z} p^-2+O(sum_{p>z}p^-4), cujo segundo termo é desprezível. Exponenciar prova (1). As afirmações também valem uniformemente em n de [N,2N) porque delta é fixa e log n/log N->1.

## 3. Cota pontual relativa para o módulo ótimo

Ponha T=floor((log n)^4). Para a>T, conte representações até a<=n^(2/3) por H/a²+1, e acima fixe m<=O(n^(2/3)): o intervalo (n/sqrt m,(n+1)/sqrt m) tem comprimento <=1. Multiplicar por O(log n) (Lambda e sup W) dá O((H/T+n^(2/3))log n)=o(H/(log n log log n)), sem condição em Q.

Para a<=T, as potências próprias m=p^e, e>=2, têm no máximo uma base por expoente no intervalo ((n/a)^(2/e),((n+1)/a)^(2/e)); concavidade e a>=1 dão comprimento <=1. O total ponderado sobre a<=T é O(T log² n), desprezível na mesma escala.

Para m primo, divida [X,X+H] em M=floor(log n) intervalos iguais. Montgomery–Vaughan, teorema 2, módulo 1: #primos em intervalo de comprimento h>1 <=2h/log h. Aqui h=H/(M a²)>1 uniformemente, e 2 log((X+H)/a²)/log h<=4+O(log log n/log n). Majorar W pelo supremo em cada subintervalo dá, como a soma de Darboux superior é 1+O(1/M) (w Lipschitz),

    sum_p W(a²p)log p <=(4+o(1)) H/a²

uniformemente em a<=T. Descartar (p,Q)=1 só aumenta a soma. Conservar (a,Q)=1 e somar dá R_Q/H <=(4+o(1))(C_Q-1)+o(1/(log n log log n)), com os dois erros uniformes em Q, inclusive se Q for maior que n^delta. Aplicar (1) a Q_* prova (2).

## 4. Entrada de média quadrática, revisada

Escreva P_a(n)=sum_p log p W_n(a²p), A0=floor(N^(1/20)), L=log log N, T_N=log N. A estimativa INDIVIDUAL da etapa 53 é

    ||P_a(n)/H_n-1/a²||_{l²(N<=n<2N)}
                  << sqrt(N) a^-2 L/T_N,      1<=a<=A0.             (4)

Revisão independente da transferência: Zaccagnini (1998), teorema p.225, com epsilon(x)=0, dá a energia de pi(t)-pi(t-h)-h/log t para x^(1/6)<=h<=x, com fator (log log x/log x)^2. Tome x=N²/a², h=sqrt(N)/a². A condição no bloco [2x,4x] também vale uniformemente, pois h/(2x)^(1/6)>>N^(1/12). Multiplique por log t para passar a theta; o erro por trocar log p por log t é O(h(h+1)/x) pelo limite trivial de inteiros. Assim integral_x^{4x}|theta(t)-theta(t-h)-h|² dt << x h² (L/T_N)^2. Para V(t)=W_n(a²t), Fubini em [p,p+h] e Lipschitz O(a²/H_n) dão P_a(n)-H_n/a²=(1/h) integral V(t)[theta(t)-theta(t-h)-h]dt+O(h log N). Os interiores de suporte de V são disjuntos em n, integral V²<<N/a². Cauchy–Schwarz e soma das energias dão (4), com erro quadrático normalizado O(N h² log² N/N²)=O(a^-4 log² N), absorvido em N a^-4 (L/T_N)^2. As constantes são uniformes em a. Não se invoca RH, nem se transforma (4) em estimativa pontual sem conjunto excepcional.

## 5. Cota inferior simultânea mesmo com Q escolhido após a janela

Escolha J=floor(L log N) e eta=1/L. Para cada primo a<=J, (4) e Chebyshev mostram que o número de n com |a²P_a(n)/H_n-1|>eta é O(N L^4/T_N²). Há O(log N) primos <=J pelo TNP, logo a união dessas exceções tem tamanho O(N L^4/T_N). Aqui J<=A0 eventualmente. Fora da união, simultaneamente para todos os primos a<=J, P_a(n)/H_n >=(1-eta)/a².

Para cada Q<=n^delta, os primos p que entram em P_a(n), a<=J, satisfazem p>n²/J²>Q. Portanto todos são coprimos a Q. O termo R_Q é positivo e inclui integralmente P_a(n) para cada a primo<=J que não divide Q. Assim

    R_Q/H_n >= (1-eta) sum_{a primo<=J,a não divide Q} a^-2
              >= (1-eta) sum_{p_k<a<=J,a primo} a^-2.                (5)

A última desigualdade é cardinalidade: Q tem no máximo k fatores primos distintos; retirar os primeiros k primos maximiza a soma retirada entre os primos<=J (e k<pi(J) para N grande). Não há custo de união sobre Q, e o próprio Q pode depender de n ou dos dados. Como J/p_k->infinito, a cauda sum_{a>J} a^-2 sobre primos é o(sum_{a>p_k} a^-2) pelo TNP. Portanto (5) dá (1-o(1))/(delta log n log log n) simultaneamente, fora da exceção indicada. Este argumento depende crucialmente da positividade de R_Q, e não é transferível automaticamente para E_Q assinado.

## 6. Cota superior relativa fora de exceções para Q_*

Ponha Q_0=Q_*(N). Então Q_0 divide Q_*(n) em todo o bloco. Defina S_0=C_{Q_0}-1 ~ 1/(delta log N log log N). Pela desigualdade triangular em l², (4) dá

    || sum_{2<=a<=A0,(a,Q_0)=1} |P_a(n)/H_n-1/a²| ||_2
          << sqrt(N) S_0 L/T_N.

Ao contrário da soma sem filtro da etapa 53, o fator S_0 é retido. Por Chebyshev, a soma de módulos é <=S_0/L fora de O(N L^4/T_N²) bases. A cauda a>A0 física custa O((H_n/A0+n^(2/3))log n) pela contagem da seção 3; potências próprias para a<=A0 custam O(A0 log² n); ambas são o(H_n S_0/L). A cauda teórica sum_{a>A0}a^-2<=1/A0 também é o(S_0/L). Para a<=A0, os primos em P_a são >Q_*(n), logo a restrição (m,Q)=1 é automática ali. Podemos restringir a soma de módulos ao subconjunto (a,Q_*(n))=1 pois Q_0 divide Q_*(n). Resulta

    |R_{Q_*}/H_n-(C_{Q_*}-1)| <= S_0/L+o(S_0/L).

Como C_{Q_*}-1~S_0 uniformemente no bloco, temos a cota superior relativa desejada. Juntando à seção 5 obtém-se (3), incluindo a cardinalidade explícita da exceção. O argumento não controla uma eventual lacuna entre quadrados, que pode estar no conjunto excepcional.

## 7. Consequência para a pesquisa

O piso de R_Q sob a restrição Q<=n^delta não pode ser assintoticamente menor que H/(delta log n log log n) na maioria das janelas, nem com seleção adaptativa de Q. O primorial máximo é suficiente para atingir esse piso fora de exceções. A cota pontual (2) permite manter o custo de quadrados abaixo da escala H/log n; isso já era conhecido em ordem, agora com constante explícita e otimização da escala. Não se deduz uma cota pontual inferior para R_Q, nem se excluem todas as exceções. Tampouco se obtém nova cota decisiva de E_Q/H<2. A etapa 81 continua sujeita à revisão dos lemas 65 e 77; a presente dedução não depende deles. Decisão: evitar novas otimizações de Q como pretenso meio de reduzir o resíduo par; a questão decisiva continua o setor assinado. Sem originalidade científica reivindicada, certificação Lean, revisão externa ou limiar efetivo.

Fontes primárias conferidas visualmente: A. Zaccagnini, Primes in almost all short intervals, Acta Arith. 84 (1998), 225–244, p.225, https://matwbn.icm.edu.pl/ksiazki/aa/aa84/aa8432.pdf ; H. Montgomery e R. Vaughan, The large sieve, Mathematika 20 (1973), 119–134, p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . O TNP clássico e a soma parcial são entradas; as otimizações e a retenção da escala relativa são deduzidas acima.

## 8. Testes executados

Corpo de run em optimal_square_budget_test.js executado em V8 antes de criar o commit, resultado {"optimizerChecks":5000,"tailChecks":5000,"foldChecks":62040,"weightChecks":660,"lowerChecks":660,"windows":110}. Crivo SPF até 260000; Q=1..5000 para o produto de Euler (comparação racional em BigInt) e a cauda truncada de recíprocos de quadrados de primos (até 31, denominador comum exato); 110 janelas n=64,68,...,500, fatoração e convolução quadrática comparadas por inteiro e por janela para seis módulos, com log p substituído pelo peso positivo inteiro p%13+1 e numerador inteiro de W. Os testes são finitos, não validam Zaccagnini, o TNP ou a constante assintótica. Não foi executado Node separadamente. Sem merge, PR upstream, force, build remoto solicitado ou despesa externa iniciada.
