# Etapa 136 — Otimalidade em média do erro positivo semiprimo sob primorial móvel

14/12/2026. HEAD inicial 9ebea6b106f25bdce33401f680d3bb7caa9d668e (135); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 110,133–135. A testemunha isolada da 135 é aqui ampliada a uma família de densidade suficiente para saturar a ordem da majorante positiva. Não é limite inferior da soma assinada.

## 1. Resultado

Mesma notação da 135: H=2n+1, L=log n, W(t)=30v²(1-v)², v=(t-n²)/H; U_2(Q;n)=H^-1 sum W(t) max(Delta,0) na janela aberta, t=a²pq com p<q primos distintos, (t,Q)=1; Delta=A(t)-m(a,pq)A(pq). A(s)=sum_{d|s,d<sqrt(s)} lambda(d) log(s/d²). Fixe D>0 e Q_n produto dos primos <=D log n. Então

    (1/N) sum_{N<=n<2N} U_2(Q_n;n) asymp_D 1/(log^5 N loglog N).      (1)

A metade superior é a 135(1). A inferior abaixo reutiliza a entrada de incidência 110/134(5), incondicional, ainda sem auditoria independente. Não se assume RH. Em particular não existe uma cota pontual uniforme o_D(1/(log^5 n loglog n)) para U_2. Isso não impede uma melhor cota para o erro assinado.

## 2. Câmara positiva explícita

Seja Z grande, a=r s w com três primos distintos em [2Z,3Z], gcd(a,pq)=1, pq>=a², e x=log(q/p) em [2.3 log Z,2.6 log Z]. Ponha u_i=2 log r_i (r_i=r,s,w). A fase residual de a é o produto das três medidas delta_{-u_i}-delta_0+delta_{u_i}. Da fórmula física 134/135,

    Delta=-sum_{e in {-1,0,1}³} (-1)^{#zeros(e)} (|sum_i e_i u_i|-x)_+.

Confirmação do sinal: os divisores p,q do núcleo têm lambda=-1; 1,pq não contribuem pois log(pq)>=2log a. Para Z suficientemente grande, cada u_i=2log Z+O(1). As somas com um termo não nulo, dois opostos, ou três de sinais mistos têm módulo <=2log Z+O(1)<x. Somente as seis somas de dois termos de mesmo sinal (coeficiente -1) e as duas somas de três termos de mesmo sinal (coeficiente +1) ultrapassam x, pois os pares têm módulo 4log Z+O(1). Portanto, com U=u_1+u_2+u_3,

    -Delta=2[(U-x)-sum_{i<j}(u_i+u_j-x)]=4x-2U,
    Delta=4 log(ap/q) >= 1.6 log Z.                                (2)

A expressão é exata na câmara, não apenas uma aproximação. O limite inferior segue de log a>=3log Z e x<=2.6log Z. Não se usa a testemunha numérica da 135.

## 3. Contagem em caixas macroscópicas

Ponha Z=D log(2N), de modo que todos os fatores de a excedam D log n em N<=n<2N. Pelo TNP existem asymp Z/log Z primos em [2Z,3Z] e asymp (Z/log Z)^3 produtos a distintos (usar trios não ordenados). Para cada a, escolha números x_j em [2.35 log Z,2.55 log Z], espaçados de 2; há asymp log Z escolhas. Defina

    P_j=(1.2N/a) exp(-x_j/2), B_j=(1.2N/a) exp(x_j/2);
    p in [P_j,1.1P_j], q in [B_j,1.1B_j], ambos primos.

Os intervalos de p são disjuntos para j distintos (fator e entre escalas). Para N grande, p<q, p,q>a, p,q>Z, pq>=a², e x=log(q/p) difere de x_j no máximo log 1.1, logo (2) vale. Temos a sqrt(pq) em [1.2N,1.32N], portanto n=floor(sqrt(t)) em [N,2N); t não quadrado. A decomposição t=a²pq é única, portanto não se contam testemunhas em duplicidade nem entre a distintos. Todas sobrevivem à máscara Q_n.

As escalas P_j,B_j são N vezes potências limitadas de Z e seus logaritmos são assintóticos a log N, uniformemente em a,j. Pelo TNP global aplicado a intervalos de razão fixa 1.1, cada caixa contém >> N²/(a² log² N) pares, uniformemente (os menores extremos tendem a infinito). Nenhuma assíntota de primos em intervalos curtos é assumida. Somar j e depois a fornece

    M >> N² log Z/log² N * sum_{a escolhido} 1/a²
      asymp em ordem inferior N²/(Z³ log² Z log² N).                 (3)

Aqui sum_a 1/a² asymp 1/(Z³ log³ Z) pois a está entre 8Z³ e 27Z³.

## 4. Controle dos bordos da janela ponderada

Não se pode usar (3) diretamente porque W se anula nos bordos. Fixe delta em (0,1/4). Para cada n,a escolhido, temos a<=n^.001 para N grande, e p em (n/a²,n], pois q<a²p (pela câmara) e n<a sqrt(pq)<n+1. Aplique a entrada 134(5) derivada da 110, com sigma=1/60, a cada um dos dois intervalos de comprimento delta H nos extremos da janela, p em (n/a²,n]. São admissíveis p>=n^.9 e q>n^(1/60). Dividindo a contagem ponderada por log p>>log N, usando Mertens sum log p/p <=2log a+O(1), G(D_s) asymp log N (D_s=floor(n^(1/60)), distinto do parâmetro D do primorial), a quantidade nos bordos é

    << delta H log(2a)/(a² log² N) + n^(25/26+1/30+o(1)).

O expoente 25/26+1/30<1. A constante principal não depende de delta. Somar sobre N<=n<2N e os a escolhidos dá

    << delta N²/(Z³ log² Z log² N) + N^(1+25/26+1/30+o(1)).

O número de a é polilogarítmico, absorvido no o(1) do expoente; o segundo termo é o(pequena escala principal) pois Z~log N. Escolha delta fixo suficientemente pequeno em função da constante inferior de (3) e da superior dos bordos. Para N grande, restam >> N²/(Z³ log² Z log² N) testemunhas com delta<v<1-delta, W>=30delta²(1-delta)². Cada uma contribui pelo menos c_delta log Z/H ao U_2, por (2); H<=4N+1. Somando e dividindo por N segue o limite inferior >>1/(Z³ log Z log² N), que é a ordem de (1). O superior vem da 135(1), cujo termo de economia em potência de n é desprezível.

Revisão da entrada: Granville–Ramaré Teor.9 com índice 2 dá y^(19/24) x^(1/12), e x<=O(n^(2+1/26)) implica expoente 25/26. A condição y<=x^(3/5)/5 vale pois x>>n^(2-.002-1/30) e y<=n. Erdős–Turán, com pesos positivos log p e K=n^(1/26), produz a discrepância; a expansão dos pesos Selberg da 110 custa D_s². Não se introduziu estimativa bilateral de pares primos. A 110, seções 3–4, e a 134, seção 3, foram relidas; o novo resultado depende dessa entrada interna não certificada independentemente.

## 5. Evidência executada

Código triple_positive_sharpness_test.js, corpo run executado duas vezes em V8 com saída idêntica antes da criação da árvore. Testes para primos em [2Z,3Z], p próximo de a/Z, q próximo de p Z^(5/2) (não são as caixas assintóticas da seção 3). Primalidade testada por Miller–Rabin com sete bases para n<2^64. A comparação de todos os 27 termos de suporte usa razões inteiras exatas, e a fórmula exp(Delta)=(ap/q)^4 é verificada por enumeração independente de divisores em BigInt. Também se verifica exp(Delta)>Z. A razão mínima descritiva Delta/log Z usa ponto flutuante. Saída:

```json
{
  "total": 128,
  "activeChecks": 3456,
  "minDeltaOverLogZ": 3.2083746138816283,
  "rows": [
    {
      "Z": 1024,
      "primes": 130,
      "cases": 64
    },
    {
      "Z": 4096,
      "primes": 441,
      "cases": 64
    }
  ]
}
```

Os testes não certificam a incidência, o TNP ou a assíntota.

Fontes primárias consultadas visualmente: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teor.9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I, Teor.III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949) p.305, eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf .

Decisão: encerrar a tentativa de reduzir a ordem da parte positiva isolada do erro semiprimo sob primorial ótimo; melhorar a soma assinada exigiria explorar a contribuição negativa ou outro método. Não é cota inferior de E_Q, não melhora R_Q, não obtém E_Q/H<2, não resolve Legendre nem RH. Não há certificação Lean, revisão independente ou reivindicação de novidade na literatura. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
