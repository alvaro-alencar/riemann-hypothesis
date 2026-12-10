# Etapa 23 — Controle de todos os coeficientes negativos de quatro fatores

10/12/2026. Continuação da Etapa 22 (commit 2e68fbf4858e9f663843ea336d20a355f6d1aec4), na branch audit/esmeralda-riemann-etapa22. Demonstração em texto, não formalizada em Lean. Nenhuma prova de Legendre ou reivindicação de originalidade. Esta estimativa de contagem é incondicional; sua utilização na redução anterior de Vaughan pressupõe RH.

## 1. Enunciado e geometria da exceção

Sejam X=n², H=2n+1, B=(n+1)², R=floor(n^(1-3delta/2)), V=floor(n^delta), 0<delta<=1/100 fixo. W(l)=w((l-X)/H), com w o kernel não negativo, unimodal, contínuo, positivo em (0,1), integral 1, fixado antes do limite, como na Etapa 15. O coeficiente b_R é o da Etapa 18. A restrição P^-(l)>n^c pode ser omitida nesta cota.

Pela Etapa 20, a única configuração negativa de quatro fatores que não fora controlada era l=p a b d, quatro primos distintos, p>R, a<b<d<=R, m=a b d>R e b d<=R. O coeficiente é exatamente -log p. As outras configurações têm coeficiente não negativo ou são zero (no caso de dois primos acima de R e cofator com dois primos distintos).

**Proposição:** a soma de W(l)|b_R(l)| nessa exceção satisfaz

    T4 <= C H delta [1+log²(1/delta)] + o_{delta,W}(H).

C é absoluta, em particular independente de c, delta e W. O restante pode depender dos parâmetros fixos; não se afirma uniformidade quando variam com n. O resultado permite escolher delta para tornar o coeficiente relativo arbitrariamente pequeno.

De fato, como p>R, temos R<m<B/R, e b d<=R implica m<=aR. Portanto m pertence a (R,M_a], M_a=min(B/R,aR), com largura logarítmica

    log(M_a/R)<=min(log a, 4delta log n)

para n suficientemente grande, delta fixo. Usamos R>=n^(1-2delta), B/R<=n^(1+2delta), B/R²<=n^(4delta). Esses limites decorrem das escalas, incluindo arredondamentos.

## 2. Lema de contagem para um cofator fixado

Fixe um inteiro positivo d0 que será a ou ab; em ambos os casos d0<=n^(1/3+delta) para n grande, usando a³<=m<=B/R no primeiro caso e o corte do §3 no segundo. Seja (Y1,Y2] contido em [X,B], h'=Y2-Y1. Considere pares positivos (q,p) com

    R/d0 < q <= M_a/d0,
    Y1 < d0 q p <= Y2.

Incluímos todos os p positivos nesta contagem, não somente p>R. Impomos que pq não tenha fatores primos <=z0, com z0=n^(1/(100 s0)), s0 uma constante absoluta grande do lema fundamental do crivo. A contagem é majorada por

    C h'/(d0 log² n) log(M_a/R)
      + O(log³(2n)[n^(0.76+2delta)/d0+n^(0.635+delta)]).

Demonstração. Ponha D0=n^(1/100) e K=floor(n^(1/4)). Para q1,q2 inteiros positivos <=D0, a contagem sem crivo e com q1|q, q2|p é exatamente

    sum_{R/d0<q<=M_a/d0,q1|q}
      (floor(Y2/(d0 q q2))-floor(Y1/(d0 q q2))).

A parte não arredondada é

    h'/(d0 q1 q2) log(M_a/R) + O(H/R).

Isto segue da soma harmônica sobre q=q1 j. O erro de extremos é uniforme inclusive em caixas estreitas.

Para os pisos, particione j em O(log n) intervalos diádicos j~J. A fase para Y=Y1 ou Y2 e frequência ell>=1 é f(j)=ell Y/(d0 q1 q2 j). O teste de segunda derivada de van der Corput (ver também Etapas 19 e 21) dá

    |sum exp(2 pi i f(j))|
       << sqrt(ell Y/(d0 q1 q2 J))
          + sqrt(d0 q1 q2 J³/(ell Y))
       << ell^(1/2) n^(1/2+delta)
          + ell^(-1/2) n^(1/2+3delta+1/200)/d0.

Aqui J~q/q1, q>R/d0>=n^(1-2delta)/d0 e q<=n^(1+2delta)/d0. O comprimento de cada bloco é O(n^(1+2delta)/d0). A desigualdade de Erdős–Turán, integrada para as partes fracionárias, limita o erro de pisos no bloco por

    O(n^(3/4+2delta)/d0 + n^(5/8+delta)
      + n^(1/2+3delta+1/200)/d0).

A diferença de pisos é controlada por duas dessas estimativas, para Y1 e Y2. O termo H/R é absorvido. Somar os blocos custa O(log n).

Para um divisor e livre de quadrados <=D0, a condição e|pq é expandida em 3^omega(e) termos por 1_{r|pq}=1_{r|p}+1_{r|q}-1_{r|p,q} para cada primo r|e. A densidade é g(e)=prod_{r|e}(2/r-1/r²). O lema fundamental superior (dimensão 2, coeficientes de módulo <=1) aplica-se com nível D0 e z0=D0^(1/s0), independentemente de delta. Mertens dá prod_{r<=z0}(1-g(r))<<1/log² n. Somar os restos de crivo custa O(D0 log² n), pois 3^omega(e)<=tau_3(e). Obtemos o enunciado do lema; a parcela n^(1/2+3delta+1/200)/d0 é absorvida por n^(3/4+2delta)/d0 para delta<=1/100.

Referências de entrada: T. Tao, 254A Notes 4, Some sieve theory, Lema 17/Corolário 19, https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ ; Mertens, https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html ; Montgomery e Vaughan, Multiplicative Number Theory II, teste de segunda derivada e desigualdade de Erdős–Turán, https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf . Usamos resultados clássicos, sem assumir distribuição de pares de primos.

## 3. Dois casos e soma dos erros

Fixe theta=1/20 e L=log n.

Caso A: b>=n^theta. Fixe somente a (primo <=n^(1/3+delta)); tome d0=a e q=b d. Os fatores primos de q são >=n^theta. Como p>R, o produto pq sobrevive ao crivo até z0<n^theta. Contar q como inteiro em vez de produto de dois primos é majorante válido. Para a configuração original, q tem fatoração única b<d.

Caso B: b<n^theta. Fixe a,b primos distintos, a<b<n^theta, e tome d0=ab, q=d. Temos q=m/(ab)>n^(1-2delta-2theta)>z0 e q primo. O par pq sobrevive ao crivo. Há no máximo n^(2theta) escolhas de a,b.

Em cada caso, o lema vale para qualquer subintervalo (Y1,Y2]. Pela representação por superníveis de W e sua unimodalidade, o termo principal com h' substitui-se por H, sem multiplicar por ||W||inf. O erro é multiplicado por ||W||inf, fixo. Ponderar pelo coeficiente log p<=log B custa O(log n).

A soma dos restos é o(H), pois a soma de 1/d0 sobre os cofatores é O(log² n), e há no máximo O(n^(1/3+delta)+n^(2theta)) escolhas. O maior expoente sem o fator 1/d0 é 5/8+1/100+1/3+2delta <=0.988334; o expoente da primeira parcela é <=0.78. Todos os fatores logarítmicos são absorvidos pela margem. Os cálculos dos expoentes foram testados em aritmética racional.

## 4. Somas de Mertens: perda relativa que tende a zero

Após multiplicar por log p, os termos principais, divididos por H, são majorados por constantes absolutas vezes

    A1 = sum_{a primo<=n^(1/3+delta)} (1/a) min(log a/L,4delta),
    A2 = sum_{a<b<=n^theta, a,b primos} (1/(ab)) min(log a/L,4delta).

Não há dependência de c. Seja T=n^(4delta). Note que 4delta<=0.04<theta. Para A1, a<=T custa O(delta)+O(1/L) por sum log p/p=log y+O(1). Para a>T, Mertens para sum 1/p fornece O(delta[1+log(1/delta)])+o(1).

Para A2, divida em b<=T, a<=T<b e T<a<b. No primeiro caso, sum_{a<=b} log a/a<<log b; logo o custo é O(delta)+o(1). No segundo, o produto da soma de log a/(a L) até T, O(delta)+o(1), com a soma de 1/b entre T e n^theta dá O(delta[1+log(1/delta)])+o(1). No terceiro, majoramos pela soma sobre todos a,b>T, obtendo O(delta[1+log²(1/delta)])+o(1). A relação de Mertens entre dois expoentes fixos é sum_{n^u<p<=n^v}1/p=log(v/u)+o(1), para 0<u<v fixos.

Isso prova a proposição. A constante principal não depende do expoente de rugosidade ou da altura máxima de W. Não se usou o crivo para afirmar uma cota inferior para primos.

## 5. Consequência para a Etapa 22

Combine as Etapas 20, 21, 22 e 23. Além dos semiprimos de menor fator <=n^(1/4) (limite 2 log(4/3) H+o(H)) e da região com dois primos >R (O(delta H)+o(H)), podemos descartar a exceção de quatro fatores com um único primo >R com a perda desta etapa. Todos os demais coeficientes com três ou quatro fatores são não negativos, como demonstrado na Etapa 20.

Sob RH e a redução das Etapas 17–18, para escolhas fixas adequadas (delta suficientemente pequeno, depois tolerância de crivo e c), continua possível reservar uma margem de 0.4 H antes dos resíduos não controlados. Não se reivindica uma margem numérica maior. A parcela negativa restante pode ser restringida aos semiprimos com menor fator em (n^(1/4),R] e aos compostos de cinco ou mais fatores, após retirar os casos exatamente nulos. Ainda não há cota suficiente dessa parcela. Em particular, a proposição não demonstra Legendre.

Testes e hashes: Etapa 24. Sem alteração da main ou da prova upstream.
