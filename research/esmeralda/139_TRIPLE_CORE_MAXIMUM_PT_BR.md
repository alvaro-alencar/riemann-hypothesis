# Etapa 139 — Máximo exato dos trios e exclusão de núcleos desequilibrados

14/12/2026. HEAD inicial 3379dce2600c9f09d465df2b0920432a10f169e8 (138), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 134, 136–138. A 138 reduziu a contribuição positiva principal à classe de trios simples. Aqui obtemos máximo exato global da função física nessa classe e uma condição de exclusão para trios muito desequilibrados, além de uma cota da cauda de primos grandes. Não é cota da massa semiprima total.

## 1. Teorema algébrico

Para quaisquer 0<u<=v<=w, seja mu_h=delta_{-h}-delta_0+delta_h, c=mu_u*mu_v*mu_w e D(x)=-sum_s c_s (|s|-x)_+, x>=0. Então

    max_{x>=0} D(x)_+ = 2(2u-w)_+.                              (1)

Em particular D nunca é positivo se w>=2u; se w<2u, seu máximo positivo é atingido em x=w. Para x>=w, há ainda critério exato:

    D(x)>0  sse  x-w < min((u+v-w)/2, 2u-w).                    (2)

Prova: defina K(y)=sum_s (mu_u*mu_v)_s (s-y)_+ para y>=0. Por expansão,
K(y)=(u+v-y)_+-(v-y)_+-(u-y)_++(v-u-y)_+. Assim

    0<=y<=u: K(y)=max(y,v-u);
    u<=y<=v: K(y)=max(u,v-y);
    y>=v:    K(y)=(u+v-y)_+.

Em particular K>=0, K(y)+y>=v-u (se y>=v-u é imediato; caso contrário as duas primeiras faixas dão a desigualdade). Pela simetria e massa 1, a extensão da soma de dobradiças a argumentos negativos é K(|y|)+(-y)_+. Portanto, para x>=0,

    F(x):=-D(x)/2
       = K(|w-x|)-K(x)+(w-x)_+ + (u+v-w-x)_+.                 (3)

Aqui usamos x+w>=v. Ponha b=u+v-w<=u e c0=v-u>=0.

Se x>=w, y=x-w>=0, então F=K(y)-(b-y)_+; se y>=b, F>=0. Caso y<b, y<=u e F=max(y,c0)+y-b>=c0-b=w-2u. A negatividade é equivalente a 2y<b e y<b-c0=2u-w, provando (2).

Se x<=w, y=w-x>=0, então F=K(y)+y-K(x)+(b-x)_+. Se y>=u, K(y)+y>=max(u,c0), que domina K(x) em todo x>=0, logo F>=0. Resta y<u, quando K(y)=max(y,c0). Para x<=u, se K(x)=c0, F>=0; senão K(x)=x e F>=c0+w-2x>=w-2u. Para u<=x<=v, se K(x)=v-x>u, K(x)<=c0, logo F>=0; senão K(x)=u e F>=c0+y-u>=w-2u (pois x<=v). Para v<=x<=w, K(x)=(b+y)_+. Se b+y<=0, F>=0; senão F>=c0-b=w-2u. Portanto F>=min(0,w-2u) globalmente. Em x=w, F=c0-b_+; se w<2u, b>c0 e F=w-2u. Se w>=2u, D=0 fora do suporte e nunca positivo. Isso conclui (1). A prova vale para pesos reais arbitrários, não requer distribuição de primos ou RH.

## 2. Consequências aritméticas

Use A(t)=sum_{d|t,d<sqrt(t)}lambda(d)log(t/d²). Para t=a²pq, p<q primos, a=r s l com r<s<l primos distintos, gcd(a,pq)=1 e pq>=a², a identidade 134(4) em sua forma geral fornece Delta=A(t)-A(pq)=D(log(q/p)) com u=2log r, v=2log s, w=2log l. Logo

    Delta_+ <= 4 (log(r²/l))_+;                                (4)
    l>=r² implica Delta<=0 para TODO p,q admissível.

Na faixa q/p>=l², (2) se traduz exatamente em

    Delta>0 sse l²<=q/p<min(a,r^4).                            (5)

A igualdade no máximo (1) é da função contínua; x=w não é atingível por dois primos distintos p,q porque q=p l² seria composto. Não se afirma que o máximo aritmético seja atingido. O resultado 136 descrevia uma câmara positiva para trios comparáveis; (4) elimina globalmente trios desequilibrados, inclusive fora daquela câmara.

## 3. Cauda pontual de trios simples

L=log n, H=2n+1, kernel W da 134, Q_z primorial até z>=2. Denote U_{3,>Y} a contribuição normalizada H^-1 sum W Delta_+ restrita aos a=r s l livres de quadrados com r<s<l, l>Y>=z. Aqui Delta inclui a multiplicidade m(a,pq) da 134 para casos de sobreposição. Reutilizando a cota de incidência 134(1)/(5), temos, uniformemente em Y>=z>=2,

    U_{3,>Y} << 1/(L² Y max(z,sqrt(Y))² log Y)+n^(-1/4000).      (6)

Em particular para Y>=z² a cota é O(1/(L² Y² log Y)+n^-1/4000). Prova: a>n^.001 custa O(n^-1/4000) pela 134. Para a pequeno, pq>=a² e somente q<a²p pode dar erro. Aí p>n/a²>a, de modo que a e pq são coprimos. Por (4) toda contribuição positiva exige l<r²; portanto r>R=max(z,sqrt(Y)), s>=r e log a<=5log r. A majorante 134(1) restrita ao subconjunto desses a, com tau(a²)=27, é no máximo constante vezes

    L^-2 sum_{r>R} (log r)^2/r²
                  * sum_{s>=r} 1/s² * sum_{l>Y} 1/l².

Relaxamos ordenação e distinção das duas somas internas somente para majorar. Pelo TNP/Chebyshev e soma parcial, sum_{p>=r}p^-2 << 1/(r log r), sum_{p>Y}p^-2 << 1/(Y log Y), sum_{p>R} log p/p³ << 1/R². Isso prova (6). Sem a exclusão l<r² a mesma estimativa teria R=z, perdendo o fator z²/Y quando Y>z². Não reivindicamos economia no total U_2: a ordem inferior média da 136 continua. Para z~D log n, a contribuição positiva de trios com l>z² é agora O_D(L^-6/log L), além do erro de potência. A cota depende da entrada de incidência interna 110/134 ainda sem revisão independente; a prova algébrica (1)–(5) independe dela.

## 4. Fontes e testes

Conferidas visualmente as fontes primárias Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305, eq.1.1/1.4, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teor.9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf . O índice 2 fornece y^(19/24)x^(1/12), como em 134(5); não se reivindica auditoria independente da entrada de crivo.

Código triple_core_maximum_test.js, corpo run executado duas vezes em V8 com a mesma saída antes da publicação. Para pesos inteiros ordenados de 1 a 45, enumera independentemente as 27 dobradiças e todos os pontos de quebra, incluindo x=w. A função é linear por partes, logo essa enumeração testa o máximo em todo x>=0 para cada configuração finita. O teste de (2) nos pontos amostrados não é prova independente para pesos reais. Na parte aritmética, primos reais por divisão de teste, p>a e q>p. Razões exp(A) por enumeração independente de divisores e comparação BigInt exata para (4)–(5); nenhuma tolerância numérica. A amostra não é aleatória nem representativa das janelas assintóticas. Saída:

```json
{
  "triples": 16215,
  "checks": 207087,
  "balanced": 4324,
  "arith": 1760,
  "arithPositive": 454,
  "unbalanced": 960,
  "rightChecks": 817
}
```

Nenhum teste certifica o crivo, as estimativas assintóticas ou originalidade científica.

## 5. Decisão e limites

Para o erro positivo principal basta estudar trios com l<r² e controlar separadamente os restos da 138. A localização é real, não uma reformulação de integral. A melhoria (6) é apenas para uma subclasse da cauda; ainda não melhoramos o total E_Q/H nem R_Q (quadrados próprios da parte ímpar), e não obtivemos E_Q/H<2, certificação Lean ou revisão independente. Legendre e RH seguem abertas. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
