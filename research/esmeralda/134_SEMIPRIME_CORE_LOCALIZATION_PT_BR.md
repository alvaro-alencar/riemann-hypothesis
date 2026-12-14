# Etapa 134 — Economia quadrática logarítmica no erro do núcleo semiprimo e otimalidade em média

14/12/2026. HEAD inicial e9722871b4a449560b625048eeedd17d0b72b9b0 (133); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,82,110,112,116,122,131–133. A 133 fornece erro O((loglog n)^2/log n) no setor r=2. Aqui mudamos para a localização física da 133 e o crivo recíproco da 110, conservando ambos os fatores primos. Não é redução da massa dos semiprimos em si nem prova de Legendre/RH.

## 1. Resultado incondicional

L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H. Janela aberta. A(s)=sum_{d|s,d<sqrt(s)}lambda(d) log(s/d²), para s não quadrado de paridade par. Escreva t=a²pq, p<q primos distintos, D(a)=tau(a²), m(a,pq)=prod_{r^h||a,r|pq}(h+1). Defina

    F_2(Q;n)= H^-1 sum_{t=a²pq,(t,Q)=1} W(t)|A(t)-m(a,pq) A(pq)|.

A decomposição é única; todas as somas sobre t usam a janela acima. Provamos, uniformemente em Q arbitrário e subconjuntos (constante absoluta, kappa=1/4000),

    F_2(Q;n) << L^-2 sum_{a>=2,(a,Q)=1} D(a)(log a)^2/a² + n^(-kappa).   (1)

Em particular F_2(1;n)=O(L^-2), sem RH. Para primorial até z>=2,

    F_2(Q;n) << (log z)/(z L²) + n^(-kappa).                           (2)

Para z~D0 log n (D0>0 fixo), (2) é O_D0(loglog n/log³ n). O erro da 133 para tal Q era O((loglog n)^2/(Lz)+n^(-1/20)). Além disso,

    (1/N) sum_{N<=n<2N} F_2(1;n) asymp (log N)^-2.                    (3)

Logo a ordem em (1) para Q=1 é ótima como majorante pontual uniforme, no sentido de que não se pode substituí-la por o(L^-2) em todas as janelas. (3) não é limite inferior pontual para toda janela, nem afirma otimalidade de (2).

## 2. Localização e sinal

Da identidade física (6) da 133, rederivada: a fase de t é a fase de b=pq vezes o polinômio R=sum_s c_s exp(ius/L), com c_s=c_-s, sum c_s=m, sum |c_s|<=D(a), |s|<=2log a. Isto segue agrupando os expoentes 2j,2j+1 de cada primo de expoente ímpar; para p^h||a, se p|b o fator residual é sum_{k=0}^h exp(iu(2h-4k)log p/L), e se p não divide b é sum_{k=0}^{2h}(-1)^k exp(iu(2h-2k)log p/L). Pela simetria e identidade (|x+s|+|x-s|)/2-|x|=(|s|-|x|)_+, temos

    A(t)-m A(b) = (1/2) sum_{d|b} lambda(d) sum_s c_s (|s|-|log(b/d²)|)_+.

Quando b>=a², os divisores 1,b não contribuem, e os divisores p,q dão, com x=log(q/p)>0,

    A(t)-m A(b) = -sum_s c_s (|s|-x)_+.

Assim o erro é ZERO se q>=a²p, e tem módulo <=2 D(a) log a em qualquer caso b>=a². O sinal geral não é imposto, pois c_s podem ser negativos. Quando a=r primo coprimo a pq, c_{±2log r}=1, c_0=-1, m=1; portanto o erro exato é

    -2(2log r-log(q/p))_+.                                             (4)

Para a pequeno na janela e q<a²p, temos p>n/a², q>n/a e p<=n (a>=2). Em particular p>a para a<=n^.001 e n grande, mas a localização vale até sem essa coprimalidade. A(pq)=2log p; o coeficiente do núcleo é calculado no centro sqrt(pq), não no corte original n.

## 3. Cota de incidência central

Fixe eps=.001, sigma=1/60, K=floor(n^(1/26)), D_s=floor(n^sigma). Para a<=n^eps, qualquer intervalo I de primos p contido em [n^.9,n], J=(Y1,Y2] contido na janela (comprimento h), a etapa 110 seção 3–4 fornece

    sum_{p in I,q primo>D_s, a²pq in J} log p
       <= h/(a² G(D_s)) sum_{p in I} log p/p
           + O(n^(25/26+2sigma+o(1))),                              (5)

G(D_s)=sum_{r<=D_s}mu²(r)/phi(r)=log D_s+O(1).
Revisão da entrada: para l<=D_s², o parâmetro x=kY/(a²l), 1<=k<=K, satisfaz x>>n^(2-2eps-2sigma) e x<<n^(2+1/26); cada bloco diádico y<=n tem y<=x^(3/5)/5 para n grande. Granville–Ramaré Teorema 9, índice 2, majorante O(y^(19/24)x^(1/12)(log(16y))^(11/4)), dá O(n^(25/26+o(1))). Remoção das potências próprias e soma diádica mantêm o expoente. Erdős–Turán ponderado por log p (replicação racional e continuidade) seguido de integração em níveis da parte fracionária controla a diferença de pisos com erro O(n^(25/26+o(1))); massa/K<=n^(25/26+o(1)). A expansão da forma de Selberg com |xi_i|<=1, i<=D_s, custa D_s², e densidade 1/G(D_s). Esta diagonalização e a assíntota de G foram deduzidas na 110, seção 4; não há assunção de assíntota de pares primos. O erro é uniforme mesmo se h pequeno e I variável.

Para a<=n^eps, b>=a², e os únicos erros possíveis estão em I=(n/a²,n]. Assim I está em [n^.9,n] e q>D_s automaticamente nos termos físicos. Mertens dá sum_{p in I}log p/p <=2log a+O(1), e log p >=(1-2eps)L. Dividindo (5) por (1-2eps)L e usando G(D_s)~sigma L, obtemos

    # pares centrais em J << h log(2a)/(a² L²) + n^(25/26+2sigma+o(1)).

Retiramos as condições (pq,Q)=1 e q<a²p somente no majorante positivo. Para J janela inteira, multiplique por sup W<=15/8 e pelo erro individual 2D(a)log a. Somar em a<=n^eps, mantendo (a,Q)=1, dá o principal (1) e erro O(n^(25/26+2sigma+eps-1+o(1))) depois de dividir por H; o expoente é negativo (aprox. -.004128).

Para a>n^eps, conte representações até n^(2/3) por H/a²+1; acima fixe b<=O(n^(2/3)), e a no intervalo (n/sqrt b,(n+1)/sqrt b) de comprimento <=1. Há O(n^(1-eps)+n^(2/3)) representações; |A(t)|+m|A(b)| <=2tau(t)log t=n^o(1). Assim essa cauda é O(n^(-eps+o(1))) normalizada. Ambas são O(n^-kappa) com kappa=1/4000. A série ponderada em (1) converge absolutamente. A prova é pontual, uniforme em máscaras Q inclusive adaptativas, não usa 105–108 nem RH.

Para (2), escreva E_p=sum_{h>=0}(2h+1)p^-2h, e sob produto de Euler residual os primeiros dois momentos locais de h log p são O(log p/p²) e O((log p)^2/p²), respectivamente (normalizando por E_p). O produto de E_p é limitado; a expansão do quadrado de log a dá a soma dos segundos momentos mais os produtos cruzados dos primeiros, majorada por O(sum_{p>z}(log p)^2/p²+(sum_{p>z}log p/p²)^2). Chebyshev por soma parcial dá O(log z/z+1/z²). Isso prova (2). Não se usa uma cota de crivo com constante uniforme em cardinalidade arbitrária.

## 4. Otimalidade da ordem para Q=1

Considere a=2, p em [0.55N,0.60N], q em [0.80N,0.90N]. Por TNP global há assintoticamente (0.05*0.10) N²/log² N pares. Para N grande os primos são ímpares e distintos. Todos t=4pq são não quadrados, estritamente entre N² e (2N)²; cada par determina unicamente t e n=floor(sqrt t) em [N,2N). Por (4), o módulo do erro >=2log(22/9)>0.

Não basta contar pares ignorando W, pois ele se anula nos extremos. Fixe 0<delta<1/4. Para cada n, os pares dessas caixas têm p em (n/4,n], que está em [n^.9,n] eventualmente. Aplique (5) com a=2 ao intervalo inferior v<=delta e superior v>=1-delta, cada um com h=delta H. A soma de log p/p em (n/4,n] é O(1), e log p asymp log N. Logo o número de pares nas duas regiões de bordo é O(delta H/log² N+n^(25/26+2sigma+o(1))), com constante independente de delta. Somando n no bloco, isso é O(delta N²/log² N)+o(N²/log² N), pois 25/26+2sigma<1. Escolha delta fixo suficientemente pequeno para que a primeira cota seja menor que metade da quantidade principal das caixas. Restam >>N²/log² N pares com delta<v<1-delta, onde W>=30delta²(1-delta)². Cada par contribui um erro normalizado >>1/N. Dividir a soma das janelas por N dá o limite inferior em (3); o superior segue de (1). Não se pressupõe distribuição equidistribuída de sqrt(pq) nem uma assíntota de primos em intervalos curtos.

## 5. Testes e fontes

Código semiprime_core_localization_test.js. Corpo run executado em V8 duas vezes antes de publicar. As identidades de suporte, cota e fórmula assinada para a primo usam razões BigInt exatas de exp(A) obtidas por enumeração de divisores. Testes incluem a sobreposição de fatores de a e b. As caixas de primos e o peso W usam ponto flutuante para os dados descritivos, sem certificar assíntotas. Saída efetiva:

```json
{
  "cases": 15113,
  "plateau": 1023,
  "central": 14090,
  "overlap": 863,
  "primeChecks": 5965,
  "zeroCentral": 0,
  "rows": [
    {
      "N": 128,
      "pairs": 8,
      "inside": 7,
      "normalizedMean": 0.0003524661279373517,
      "scaled": 0.008297827260107369
    },
    {
      "N": 256,
      "pairs": 8,
      "inside": 6,
      "normalizedMean": 0.0000779209823088276,
      "scaled": 0.0023959917310555565
    },
    {
      "N": 512,
      "pairs": 24,
      "inside": 23,
      "normalizedMean": 0.0000726873109872783,
      "scaled": 0.002828749848633244
    },
    {
      "N": 1024,
      "pairs": 144,
      "inside": 123,
      "normalizedMean": 0.00010491773984012544,
      "scaled": 0.005040804431967402
    },
    {
      "N": 2048,
      "pairs": 276,
      "inside": 242,
      "normalizedMean": 0.000048817933758837555,
      "scaled": 0.0028380215323308066
    },
    {
      "N": 4096,
      "pairs": 1456,
      "inside": 1293,
      "normalizedMean": 0.00006216245164120542,
      "scaled": 0.004300723763072868
    }
  ]
}
```

Fontes primárias conferidas visualmente nesta rodada: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305, eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A cota recíproca e crivo 110 e a localização 133 foram relidos; não há certificação independente dessas entradas internas.

Decisão: substituir a integração absoluta de frequência da 133, no setor semiprimo, pela contagem de incidências centrais preservando um fator primo. A ordem da nova cota é ótima em média para Q=1. Limitações: o erro é do núcleo, não a massa total dos repetidos (112/122), nem R_Q (quadrados próprios da convolução Lambda); não há melhora pontual de E_Q/H<2 nem prova de Legendre ou RH, Lean, revisão independente ou reivindicação de novidade científica. Nenhum merge, force, PR upstream, build remoto solicitado ou gasto externo.
