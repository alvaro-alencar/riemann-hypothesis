# Etapa 17 — Eliminação polinomial de fatores pequenos por crivo de dimensão 2

10/12/2026. Continuação das Etapas 15–16 (commit eb445ea12a60bf7f618d07e006b97275906ea254). Demonstrações em texto, condicionais a RH quando se usa a Etapa 16. Nenhuma prova de Legendre, certificação Lean ou alegação de prioridade científica. Nesta rodada se busca ganho real na redução do resíduo e se documentam os custos.

## 1. Resultado

Fixe epsilon=1/8, delta=epsilon/8, k e U,V,R da Etapa 16; ponha X=n², H=2n+1, b=X+H, W o kernel polinomial normalizado da Etapa 15. Defina

    b_R(l) = sum_{r|l,r>R} mu(r) alpha_V(l/r),
    alpha_V(m) = sum_{p^j|m,p^j>V} log p,
    B_Q = sum_l W(l) b_R(l) 1_{(l,Q)=1}.

Como antes, |b_R(l)|<=tau(l) log l e W é não negativo e uniformemente limitado pelo máximo de um kernel fixo.

**Proposição, sob RH.** Para toda tolerância fixa eta>0 existe c>0 fixo (dependente de eta e dos parâmetros escolhidos), de modo que, para z=n^c,

    S(n) = H + B_rough(n,z) + E(n),
    B_rough(n,z) = sum_{P^-(l)>z} W(l) b_R(l),
    |E(n)| <= eta H + o(n).

Aqui P^-(l) é o menor fator primo de l, e l=1 pode ser considerado com P^-=infinito (não está no suporte). Pode-se escolher c suficientemente pequeno de forma efetiva se todas as constantes das estimativas de entrada forem efetivas e explicitadas; não foi calculado esse valor. O resultado anterior atingia z de ordem log n. O novo corte é polinomial, com erro relativo arbitrariamente pequeno FIXADO antes de n tender a infinito, não um o(n) para c fixo arbitrário. Não se toma c variável após o limite sem nova uniformidade.

## 2. Controle assinado de múltiplos

Ponha kappa=delta/4=1/256 e D=n^kappa. A Etapa 16 dá, uniformemente para inteiros Q<=D,

    B_Q=B_1+O(n^(1/2+epsilon)),  S(n)=H+B_1+O(n^(1/2+epsilon)).

Para d>1 livre de quadrados, d<=D, por inclusão-exclusão,

    C(d)=sum_{d|l} W(l)b_R(l)=sum_{e|d} mu(e) B_e
         = O(tau(d) n^(1/2+epsilon)).

O termo constante cancela porque sum_{e|d}mu(e)=0. Portanto para qualquer família de coeficientes a_d de módulo <=2, suportada nesses d,

    sum_{1<d<=D} a_d C(d)=O(n^(1/2+epsilon) D log(2D))=o(n).

Usamos sum_{d<=D}tau(d)<=D(1+log D). Isto controla a soma ASSINADA e não a massa absoluta em múltiplos.

Uma primeira tentativa (Brun puro, grau K=O(loglog n), produtos de no máximo K primos <=D) estenderia o corte até n^(kappa/K). Seu erro pode ser limitado pelo momento divisor 4^omega(l) tau(l), usando Shiu. Entretanto não precisamos parar no expoente variável: as seções 3–5 obtêm um corte polinomial usando o lema fundamental e o segundo termo do problema dos divisores. Não se pretende que a primeira tentativa seja novidade independente.

## 3. Crivo superior e inferior

Use o lema fundamental do crivo combinatório na dimensão 2, por exemplo T. Tao, 254A Notes 4: Some sieve theory, Lema 17 e definição de coeficientes combinatórios:
https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/
Consultado o enunciado do Lema 17, as condições (22), os coeficientes de módulo <=1 e o modelo probabilístico de Problem 10. A referência foi conferida nesta rodada. O resultado clássico permite tomar z=D^(1/s), com s uma constante suficientemente grande, e coeficientes lambda_d^+, lambda_d^- (lambda_1^+=lambda_1^-=1), suportados em d<=D livres de quadrados com fatores primos <=z, de módulo <=1, tais que

    L^-(l)=sum_{d|l}lambda_d^- <= I_z(l) <= L^+(l)=sum_{d|l}lambda_d^+,
    I_z(l)=1_{P^-(l)>z}.

O lema vale com p<z ou p<=z pela convenção usual de corte; adotamos p<=z. Para a densidade multiplicativa em livres de quadrados

    g(p)=2/p-1/p²,    g(d)=prod_{p|d}g(p),
    V_g(z)=prod_{p<=z}(1-g(p))=prod_{p<=z}(1-1/p)^2,

temos sum_d lambda_d^± g(d)=V_g(z)(1+O(e^-s)), com constante absoluta para esta densidade fixa e dimensão 2. As condições de dimensão seguem dos teoremas de Mertens para primos, g(p)<=2/p, 1-g(p)>0, g(p)<=3/4. Seja

    a_d=lambda_d^+ - lambda_d^-,
    F(l)=L^+(l)-L^-(l)>=0,
    G=sum_d a_d g(d).

Então 0<=G<<e^-s/(log z)^2. A não negatividade de F também pode ser avaliada em qualquer subconjunto dos primos <=z, por escolher l o produto desse subconjunto.

Por §2,

    sum_l W(l)b_R(l)L^+(l)=B_1+o(n).

A aproximação de I_z por L^+ custa no máximo

    |B_rough - sum_l W(l)b_R(l)L^+(l)|
       <= ||W||_infty log b sum_{X<l<=b} tau(l) F(l).

Precisamos de uma cota para o último somatório, não apenas para o crivo de números sem pesos.

## 4. Problema dos divisores com dilatação e segundo termo

Para d livre de quadrados e m inteiro positivo,

    tau(dm)=sum_{e|d,e|m} mu(e) 2^omega(d/e) tau(m/e).

Basta verificar em uma potência de primo: tau(pm)=2tau(m)-1_{p|m}tau(m/p); as identidades em fatores distintos multiplicam-se. Denote D_tau(y)=sum_{l<=y}tau(l). Usamos a estimativa clássica D_tau(y)=y(log y+2 gamma-1)+O(y^(1/3) log(2y)), suficiente aqui (o expoente 1/3 é clássico; ver https://mathworld.wolfram.com/DirichletDivisorProblem.html ). Não usamos nenhum expoente recente controverso.

Para d<=D, defina A_d=sum_{X<l<=b,d|l}tau(l). Aplicando a identidade de dilatação e a estimativa a ambos os extremos X/(de), b/(de), obtemos

    A_d=H[(log X+2 gamma) g(d) - j(d)] + R_d,
    j(d)=g(d) sum_{p|d} a(p) log p,
    a(p)=1-1/(2p-1)>0,
    R_d=O((X^(1/3)log(2X)+1) 3^omega(d)).

Com efeito o termo de primeira ordem em H/(de) é H/(de)(log X+2 gamma-log(de)), e o erro de Taylor é O(H²/(Xde)). O produto dos coeficientes de 1/(de) é g(d); o coeficiente de log(de) dá log d mais a soma, sobre p|d, de -log p/(2p-1). Todos os argumentos de D_tau são grandes pois de<=D². A estimativa acima é uniforme. Somando |R_d| com |a_d|<=2 custa O(n^(2/3) D log³(2n)), pois 3^omega(d)<=tau_3(d) e sum_{d<=D}tau_3(d)<<D log²(2D). Multiplicado por log b, esse erro é o(n).

**Atenção:** não se pode ignorar j(d), nem tomar o módulo de sua soma termo a termo. A seguinte estimativa utiliza a positividade pontual de F.

## 5. Controle unilateral do segundo termo e prova

No modelo de subconjuntos de primos <=z, escolha variáveis de Bernoulli independentes I_p com probabilidade g(p). Seja F(I)=sum_d a_d prod_{p|d} I_p, não negativa em todo estado. Então E F=G. Para cada p,

    (1-g(p)) sum_{p|d} a_d g(d) = E(F I_p) - g(p) G >= -g(p) G.

Logo

    sum_d a_d j(d)
       >= -G sum_{p<=z} a(p) log p g(p)/(1-g(p))
       >= -O(log z) G.

A última estimativa segue de g(p)/(1-g(p))<<1/p e sum_{p<=z}(log p)/p<<log z. Isso prova, incluindo o segundo termo e o resto do divisor,

    sum_{X<l<=b}tau(l) F(l)
        <= O(H log X G) + O(n^(2/3) D log³(2n)).

Consequentemente o erro da aproximação de I_z é

    <<_W H (log X)^2 e^-s/(log z)^2 + o(n)
     <<_W H kappa^(-2) s² e^-s + o(n).

Escolha s grande, fixo, para tornar a constante vezes kappa^(-2) s² e^-s menor que eta, e c=kappa/s. Com a Etapa 16 e §2, segue a proposição. Não se usou uma cota inferior de crivo para primos; usou-se um crivo para aproximar uma restrição sobre uma soma ASSINADA, com controle do erro por uma sequência divisor-ponderada não negativa.

## 6. Limites e continuação

O número de fatores primos COM multiplicidades de l<=b que sobrevivem é <=log b/log z=2/c+o(1); assim tau(l) é limitada por uma constante dependente de c, pois tau(l)<=2^Omega(l). A cota não implica a positividade de S, pois o resíduo pode ser negativo da ordem de H. O valor c pode ser muito pequeno, e os exemplos finitos da Etapa 19 não representam este regime.

O lema do segundo termo foi testado em aritmética racional (log p substituído por pesos positivos inteiros, o argumento de sinal vale para quaisquer pesos positivos), inclusive polinômios com coeficientes negativos. Os testes não certificam o lema fundamental nem os erros assintóticos. Ver arquivo de testes e relatório na Etapa 19. A prova formal independente de RH permanece separada, e a novidade perante a literatura não foi estabelecida.
