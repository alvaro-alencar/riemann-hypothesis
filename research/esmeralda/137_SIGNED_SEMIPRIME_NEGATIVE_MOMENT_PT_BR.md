# Etapa 137 — Dominância negativa do erro semiprimo assinado e momento físico

14/12/2026. HEAD inicial f8088305d9b0924927df869535cc29ca0e41e6fa (136); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 110,134–136. Mantemos o sinal do erro da redução dos núcleos semiprimos, não o confundimos com o sinal da massa semiprima integral ou dos quadrados próprios R_Q.

## 1. Separação pontual com primorial

Notação 134–136: H=2n+1, L=log n, W=30v²(1-v)², v=(t-n²)/H; t=a²pq, p<q primos distintos, na janela aberta, (t,Q_z)=1, Q_z produto dos primos <=z (z>=2). A(s)=sum_{d|s,d<sqrt(s)} lambda(d) log(s/d²); Delta=A(t)-m(a,pq)A(pq). Defina S=H^-1 sum W Delta, F=H^-1 sum W |Delta|, U=H^-1 sum W max(Delta,0). Defina ainda

    B= (2/H) sum_{t=r²pq, r primo<=n^.001, (t,Q_z)=1}
                     W(t) (2log r-log(q/p))_+.

Então, uniformemente em z, com kappa=1/4000,

    |S+B| + |F-B| << 1/(z² L²)+n^(-kappa),                       (1)
    S <= -B + O(1/(z³ log z L²)+n^(-kappa)).                     (2)

A conclusão (2) retém uma contribuição favorável explícita, em vez de a substituir por zero. Não implica S<0 em toda janela, pois B pode ser zero. Todas as cotas aritméticas são sem RH, reutilizando a entrada 110/134(5) ainda não auditada independentemente.

Prova: para a<=n^.001, pq>=a²; a localização da 134 dá Delta=0 se q>=a²p, inclusive sobreposições. Caso contrário p>n/a²>a e q>p, logo coprimalidade automática. Para a=r primo a fórmula física 134(4) dá Delta=-2(2log r-log(q/p))_+ exatamente. a=1 dá zero. Restam a compostos, ou a>n^.001; a cauda grande é O(n^-kappa) pela contagem da 134. Para compostos pequenos, a prova de 134(1), antes da soma sobre a, majoriza a norma absoluta por

    L^-2 sum_{(a,Q_z)=1,Omega(a)>=2} tau(a²)(log a)²/a² + O(n^-kappa).

Sobreconte a=b r s com r,s primos>z (permitir igualdade), tau(a²)<=9 tau(b²), e (log a)²<=3[(log b)²+(log r)²+(log s)²]. Defina C_j=sum_b tau(b²)(log b)^j/b², finitos j=0,2, e P_j=sum_{p>z}(log p)^j/p². A série é <=27(C_2 P_0²+2 C_0 P_0 P_2). Pelo TNP e soma parcial, P_0<<1/(z log z), P_2<<log z/z, logo O(z^-2). Isto prova (1). Como a contribuição de B é negativa, o erro superior em (2) é majorado por U da 135(1). Nenhuma assíntota de pares primos é introduzida.

## 2. O erro assinado é estritamente negativo em média

Fixe D>0, z_n=D log n, e escreva barras para a média em N<=n<2N (com z_n móvel). Então

    B_bar asymp_D loglog N/log³ N,
    -S_bar asymp_D loglog N/log³ N,
    F_bar asymp_D loglog N/log³ N.                              (3)

Mais precisamente -S_bar/F_bar=1-O_D(1/(log² N (loglog N)²)), com o O não negativo nessa expressão. Isso usa a identidade S=2U-F e a majorante U da 135; a 136 fornece ainda a ordem inferior de U_bar (não necessária aqui). A razão não é pontual.

Prova da ordem inferior de B_bar: ponha Z=D log(2N). Escolha r primo em [2Z,3Z]. Escolha x_j em [0.6 log Z,0.9 log Z] espaçados de 2, em quantidade asymp log Z. Para cada r,j escolha

    P_j=(1.2N/r) exp(-x_j/2), C_j'=(1.2N/r) exp(x_j/2);
    p primo em [P_j,1.1P_j], q primo em [C_j',1.1C_j'].

Para N grande, p,q>r>Z; p<q, pq>=r², r<=n^.001, x=log(q/p) difere de x_j em <=log 1.1 e 2log r-x >= log Z. O inteiro t=r²pq é não quadrado, r sqrt(pq) entre 1.2N e 1.32N; n=floor(sqrt(t)) pertence ao bloco, todos os fatores sobrevivem a Q_{z_n}. As caixas de p para j distintos são disjuntas e a decomposição é única. Todos os extremos de p,q são N vezes potências limitadas de Z; seus logaritmos são assintóticos a log N uniformemente. TNP global em intervalos de razão fixa dá >>N²/(r² log² N) pares por caixa. Somando j e r, e usando sum_{2Z<=r<=3Z}1/r² asymp 1/(Z log Z), obtém-se

    M >> N²/(Z log² N).

Para W não se pode contar indiscriminadamente esses pares. Fixe delta em (0,1/4); para cada n,r os pares físicos têm p em (n/r²,n], contido em [n^.9,n] eventualmente, e q>n^(1/60). A cota de incidência 134(5), com a=r, sigma=1/60, em cada intervalo de bordo de comprimento delta H, após dividir por log p, é

    << delta H log(2r)/(r² log² N)+n^(25/26+1/30+o(1)).

O erro é uniforme no intervalo I de p e no comprimento do bordo; a constante do principal independe de delta. Somar r e n dá O(delta N²/(Z log² N))+o(N²/(Z log² N)), pois a quantidade de r é polilogarítmica e 25/26+1/30<1. Escolha delta fixo suficientemente pequeno. Restam >>N²/(Z log² N) pares com W>=30delta²(1-delta)². Cada um contribui a B pelo menos c_delta log Z/N. Dividir por N demonstra B_bar >> log Z/(Z log² N). O superior vem de F da 134, pois B<=F. Aplicar (1) com z_n~D log N, cujo erro médio é O_D(log^-4 N), prova (3). Finalmente F_bar+S_bar=2U_bar e U_bar<<_D1/(log^5 N loglog N) dão a razão anunciada.

## 3. Momento físico assinado, válido para todo a coprimo

Suponha gcd(a,pq)=1 e pq>=a². Para x>=0 estenda a correção física como função real

    D_a(x)=-sum_s c_s (|s|-x)_+,

onde a=prod r^h, e c_s são os coeficientes da convolução dos fatores sum_{k=0}^{2h}(-1)^k delta_{2(h-k)log r}. A identidade 134 diz Delta=D_a(log(q/p)). Então

    integral_0^infty D_a(x) dx = -2 sum_{r^h||a} h(h+1)(log r)².     (4)

Em particular é estritamente negativa para a>1, inclusive quando D_a(x) assume sinais positivos (136). Prova: cada fator residual tem massa 1 e primeiro momento 0 por simetria. Seu segundo momento é 8(log r)² sum_{j=1}^h (-1)^(h-j) j² =4h(h+1)(log r)², usando a recorrência T_h=h²-T_{h-1}, T_0=0. Em convolução de medidas assinadas de massa 1 e primeiro momento zero, segundos momentos somam-se exatamente pela expansão de (s+t)². Integrar cada tenda finita dá (1/2)s², com o sinal menos da correção. Isto prova (4) sem nenhuma distribuição de primos. Não autoriza substituir a soma discreta em x por uma integral; para tal seria necessária uma entrada adicional de distribuição, não demonstrada. A negatividade média discreta em (3) foi provada por contagem de caixas, independentemente de (4).

## 4. Entrada analítica e testes

Relida a prova 110, seções 3–4. Granville–Ramaré Teorema 9 com índice 2 fornece y^(19/24)x^(1/12) (fatores logarítmicos omitidos); x<=O(n^(2+1/26)) dá n^(25/26), e y<=x^(3/5)/5 é satisfeito para a pequeno. A discrepância ponderada e o custo D_s² dos pesos Selberg conduzem a 134(5). Não se reivindica nova prova independente dessa entrada. Fontes primárias conferidas visualmente: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teor.9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem, p.305 eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . Não se usa hipótese de primos em intervalos curtos.

Código signed_semiprime_negative_moment_test.js, corpo executado repetidamente em V8 antes da publicação com saída idêntica. Enumeração de divisores em BigInt e razão física comparadas por multiplicação cruzada exata; testes com p>a e q>p, portanto pq>=a² e coprimalidade. Para (4), pesos log r substituídos por inteiros positivos (identidade algébrica válida para qualquer peso real), convolução e integral por trapézios nos pontos de quebra calculadas exatamente em inteiros representáveis. Nenhuma quadratura aproximada. Saída:

{
  "exact": 12354,
  "primeCases": 8470,
  "primeNegative": 8012,
  "primeZero": 458,
  "positive": 0,
  "moments": 400,
  "breakpointChecks": 9723
}

Os casos positivos da 136 não foram buscados nesta amostra finita, cujo tamanho não cobre aquela câmara; o zero no contador positive não é evidência de sinal universal. Os testes não verificam assíntotas, a cota de incidência ou constantes efetivas.

## 5. Decisão e limites

O cancelamento assinado não requer modelar a contribuição positiva rara em média: o termo negativo de um único primo quadrado domina em ordem de grandeza. Pontualmente (2) conserva esse crédito, mas a ocorrência de B em todas as janelas não foi demonstrada. (4) oferece um momento físico de sinal inequívoco sem supor regularidade das incidências. O ganho é para o erro da redução semiprima, de ordem o(1), não para o termo principal E_Q/H; não há melhoria de R_Q, E_Q/H<2, prova de Legendre ou RH, certificação Lean, revisão independente ou reivindicação de novidade na literatura. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
