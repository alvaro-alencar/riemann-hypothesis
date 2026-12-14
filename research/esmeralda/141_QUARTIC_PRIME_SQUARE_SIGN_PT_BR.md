# Etapa 141 — Exclusão de sinal no setor de quatro fatores ímpares com quadrado primo

14/12/2026. HEAD inicial 0b022de19aeee92549a37ef7ffe8eae746f29d42 (140), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38, 82, 116, 119, 122, 133, 134, 137, 139–140. Mudança deliberada: deixar a cauda semiprima, já de ordem o(1), e investigar a parte POSITIVA do setor quartico repetido, que rompe o sinal negativo do núcleo livre de quadrados. Não é resultado sobre todo E_Q nem sobre R_Q.

## 1. Teorema geométrico

Seja B(a,b,c,d)=(1/2) sum_{eps_i=+-1} (prod eps_i) |eps_1 a+eps_2 b+eps_3 c+eps_4 d|, para pesos reais. B é simétrica e ímpar em cada coordenada. Para 0<a<=b<=c<=d, a fórmula da 38, rederivada agrupando subconjuntos complementares, é

    B(a,b,c,d)=-4 min(a,(a+b+c-d)/2)_+.

O coeficiente C de quatro pesos ímpares e um peso quadrático adicional u>0 é a soma alternada de módulos, dividida por 2, com o quinto expoente variando em {0,1,2}; escreva v=2u. A medida residual no quinto fator é delta_{-v}-delta_0+delta_v. A simetria da medida e o emparelhamento dos sinais do quarto fator dão exatamente

    C=B(a,b,c,d+v)+B(a,b,c,d-v)-B(a,b,c,d).                    (1)

Isto vale mesmo quando d-v<=0, com a extensão ímpar de B. Para v<=a provamos

    C_+ <= 4(3v/2-a)_+.                                      (2)

E para todo v>0 com d-v>=c, C<=0. Para provar, escreva M(x)=-B(a,b,c,x)/4 para x>=0, de modo que
M(x)=max(0,min(a,x,(a+b+c-x)/2,(a+b-c+x)/2)).
M é não crescente para x>=c. Se d-v>=c, M(d-v)>=M(d), M(d+v)>=0 e (1) dá C<=0. Se d-v<c e v<=a, então d-v>=a-v, e (a+b-c+d-v)/2>=a-v/2. Os quatro argumentos da função mínimo que define M(d-v) são >=a-v (o terceiro é >=(a+b)/2). Assim M(d-v)>=a-v. Também M(d+v)>=max(0,M(d)-v/2). Portanto M(d)-M(d+v)-M(d-v)<=v/2-(a-v), provando (2). Para a=b=c=d e 0<v<=a, há igualdade C=4(3v/2-a), antes da parte positiva. A fronteira v=2a/3 é ótima na classe geométrica de pesos reais; não se afirma igualdade para quatro primos distintos.

Consequência aritmética: para t=r² p1 p2 p3 p4 com r e os p_i primos distintos e p1<p2<p3<p4, use u=log r e a=log p1, etc. Então

    A(t)>0 implica p1<r³ e p4<r² p3.                         (3)

Se r²<=p1, vale ainda A(t)_+<=4(log(r³/p1))_+. Quando r coincide com um p_i, não se usa (1); mas p1<=r<r³ automaticamente. A exclusão p1<r³ vale assim para todo núcleo de quatro fatores ímpares com a parte quadrada sendo o quadrado de um único primo, inclusive sobreposição. O exemplo r=3, p_i=11,13,17,19, t=415701 tem A(t)>0 (comparação racional exata de exp A); a condição não pode ser trocada por um sinal universal não positivo.

## 2. Nova cota pontual positiva

Notação 133: t=a0² b0, b0 livre de quadrados, omega(b0)=4; H=2n+1, L=log n, W=30v0²(1-v0)², v0=(t-n²)/H, janela aberta; Q_z primorial até z>=2. Seja J4+ a soma H^-1 sum W(t) A(t)_+ sobre a0>=2 e (t,Q_z)=1. Incondicionalmente,

    J4+ << (log(2+L))³/(L z) + 1/(z²(log z)²) + n^(-1/200).   (4)

Para z~D L, D>0 fixo, isso é O_D((log log n)³/(log n)²). A 133(2), usando A(b0)<=0, já dava O_D((log log n)^4/(log n)^2) para esta parte positiva; (4) economiza um log log n. Não é melhoria da norma absoluta do setor quartico, pois preserva o sinal favorável da massa negativa.

### Prova de (4)

A cauda a0>n^.01 custa O(n^-1/200) pelo argumento elementar da 133: conte H/a0²+1 até n^(2/3), acima fixe b0<<n^(2/3) com no máximo um a0. Multiplique por tau(t) log t=n^o(1) e divida por H. Para a0 composto com Omega(a0)>=2, use a cota da 133(1) restrita ao subconjunto desses a0, ou sua prova por Shiu de fase de quatro fatores. Sua série é <=9 (sum_{p>z}p^-2)^2 sum_{(c,Q_z)=1}tau(c²)/c², marcando dois fatores primos p,q de a0, inclusive p=q, e usando tau((pqc)²)<=9tau(c²). O produto residual é absolutamente limitado e soma parcial de Chebyshev dá O(1/(z²(log z)²)). Esse descarte absoluto não é o passo decisivo.

Resta a0=r primo<=n^.01, r>z. Por (3), se A(t)>0 então o menor primo p de b0 satisfaz p<=r³, inclusive sobreposição. Escreva b0=p m, m livre de quadrados com omega(m)=3; relaxe a ordem e coprimalidades somente na majorante positiva. A fase P_s(u) é a da 133, com L fixo. O fator residual R de r tem massa m0=1 ou 2, e |R-m0|<=C min(1,(u delta)^2), delta=log r/L; explicitamente R=2cos(2u delta)-1 no caso coprimo e R=2cos(2u delta) na sobreposição. Como A(b0)<=0,

    A(t)_+ <= |A(t)-m0 A(b0)|
      <= C L integral_0^infty min(1,(u delta)^2) min(1,u log p/L)
                              |P_m(u)| du/u².                (5)

A identidade integral da 133 vale por simetria, massa nula e a fórmula integral de |x|. Todos os fatores dentro do integral da majorante são não negativos.

Para cada r,p, a janela de m tem x=n²/(r² p), y=H/(r² p), com x>=y>=x^(1/3) e log x comparable a L, uniformemente (r² p<=n^.05). Para u>=1, Shiu q=1 aplicado à função sf multiplicativa f(q)=2 min(1,u log q/L)/log(2+u), f(q^e)=0 para e>=2, dá

    (L r² p/H) sum_{m sf, omega(m)=3} W(r² p m)|P_m(u)|
        << log³(2+u).                                        (6)

De fato |P_m|<=log³(2+u) f(m); f(q)<=2, f(m)<=tau(m), e sum_{q<=x} f(q)/q=O(1) ao separar q<=exp(L/u) usando Mertens ponderado e acima usando sua forma recíproca por soma parcial. Se o corte cai abaixo de 2, log L<=log(2+u)+O(1); se fica acima de x, use somente o primeiro segmento. A constante de Shiu é uniforme nesta família, conforme Nair–Tenenbaum p.119. Para 0<u<=1, use g(q)=min(6,2log q/L), g(q^e)=0 para e>=2: a soma g(q)/q=O(1), g(m)<=tau(m)^(log_2 6), e |P_m(u)|<=u³g(m) nos m da janela. Isso substitui log³(2+u) por u³ em (6).

Agora preserve a pequena âncora ANTES da integração. Ponha B_r(u)=sum_{p<=r³} min(1,u log p/L)/p. Para u delta<=1, Mertens ponderado dá B_r(u)<<u delta. Para u delta>=1, separar em exp(L/u) dá B_r(u)<<1+log(2+u delta) (se o corte cai abaixo de 2, log log(r³)<=log(2+u delta)+O(1)). Aplique (6) em (5), some p e divida por H. O resultado por r é <=C/r² vezes

    integral_0^infty min(1,(u delta)^2) B_r(u) M3(u) du/u²,

onde M3=u³ para u<=1 e log³(2+u) para u>=1. Em [0,1] o custo é O(delta³); em [1,1/delta] use B_r<=C e obtenha O(delta log³(2+1/delta)); acima substitua u=v/delta, v>=1, e use integrabilidade de (1+log v)^4/v². O mesmo limite O(delta log³(2+1/delta)) resulta. Este passo evita a quarta potência logarítmica da 133(2) porque a pequena âncora é somada com peso recíproco ANTES de integrar. Finalmente sum_{r>z} (log r)/r² <<1/z, e log(2+1/delta)<<log(2+L). Isso prova (4), inclusive com máscaras adicionais por positividade. Nenhum resultado sobre distribuição assintótica de primos em intervalos curtos é requerido.

## 3. Testes e fontes

Código quartic_prime_square_sign_test.js, corpo run executado duas vezes em V8, com saída idêntica:
{"geometry":421200,"excluded":50244,"amplitude":44408,"sharp":144,"positive":281783,"arith":1426,"arithExcluded":189,"arithPositive":1225,"witness":{"r":3,"ps":[11,13,17,19],"t":"415701"}}
Os pesos artificiais inteiros testam (1), (2), a exclusão, a igualdade geométrica e sinais. Em primos reais distintos, o cálculo de exp A por produto racional BigInt testa diretamente (3), inclusive testemunha positiva. As duas classes de testes são finitas; não certificam (4) nem distribuição de primos. Não foram testadas assíntotas em janelas grandes nesta rodada.

Fontes primárias consultadas visualmente: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, enunciado de Shiu e uniformidade (a)-(c), https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305, eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A cota de Shiu da 133 foi rederivada na dilatação menor, não se usa o crivo recíproco 110/134. A dedução composta usa a 133(1), sem revisão independente externa.

## 4. Decisão e limites

O refinamento semiprimo foi interrompido e a investigação transferida ao setor de quatro primos de expoente ímpar. A economia é unilateral para os repetidos, não para o setor livre de quadrados, nem para todos os setores de cardinalidade variável. Os setores superiores positivos continuam podendo ter massa principal. Não houve melhora de R_Q, E_Q/H<2, certificação Lean, revisão independente ou reivindicação de novidade científica. Legendre e RH permanecem em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
