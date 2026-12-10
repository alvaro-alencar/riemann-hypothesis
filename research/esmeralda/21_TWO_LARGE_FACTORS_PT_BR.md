# Etapa 21 — Cota uniforme para a região de dois primos grandes

10/12/2026. Segunda iteração da mesma rodada. Resultado incondicional de contagem e de massa do coeficiente, usando o crivo combinatório e estimativas clássicas de somas exponenciais. Sua aplicação à redução da Etapa 20 pressupõe RH. Não há prova de Legendre. Não reivindicamos novidade da técnica de crivo.

## 1. Enunciado

Com os parâmetros da Etapa 20, seja B_2L a parcela sobre l livres de quadrados com pelo menos dois primos >R (com ou sem a restrição P^-(l)>n^c). Então

    sum_{X<l<b, l livre de quadrados, pelo menos dois primos >R}
         W(l) |b_R(l)| <= C delta H + o_{delta,W}(H).

C é uma constante absoluta, independente do expoente de rugosidade c e da escolha de delta e W (W do tipo normalizado da Etapa 15). Os limiares e o resto o(H) podem depender desses parâmetros. O termo de triprimos separadamente é O(delta² H)+o(H). Isso é mais forte, nesta região específica, que usar diretamente a constante dependente de c da Etapa 19.

## 2. Contagem de pares com um cofator pequeno fixado

Para m inteiro, 1<=m<=n^(4delta), ponha A=R+1, B=floor sqrt(b/m). Se A>B, a contagem é zero. Seja J=(Y1,Y2] contido em [X,b] e h'=Y2-Y1. Contamos pares (a,d) de inteiros positivos com A<=a<=B e Y1<m a d<=Y2. Os pares de primos q,p>R com q<=p e produto m q p em J estão contidos nesse conjunto; não precisamos impor d>=a para uma cota superior.

Escolha D0=n^(1/20). Para q1,q2 inteiros <=D0, denote por C_m(q1,q2) a contagem de pares com q1|a, q2|d. Exatamente

    C_m(q1,q2)=sum_{A<=a<=B,q1|a}
       [floor(Y2/(m a q2))-floor(Y1/(m a q2))].

Os termos principais, por soma harmônica sobre a=q1 j, dão

    (h'/(m q1 q2)) log(B/A) + O(H/A).

O erro H/A=O(n^(2delta)) é uniforme para n grande. Para as partes fracionárias, divida j em O(log n) blocos diádicos j~M, incluindo intervalos parciais. Para Y=Y1 ou Y2, e frequência ell>=1, aplique o teste de segunda derivada a f(j)=ell Y/(m q1 q2 j). Temos |f''| comparável a ell Y/(m q1 q2 M³) e

    |sum_j exp(2 pi i f(j))|
      << (ell Y/(m q1 q2 M))^(1/2)
        + (m q1 q2 M³/(ell Y))^(1/2)
      << ell^(1/2) n^(1/2+delta)
        + ell^(-1/2) n^(1/2+2delta+1/40).

Usamos M>>A/q1, A>=n^(1-2delta), M<<n/q1, Y~n² e m<=n^(4delta). Os limites são uniformes em delta<=1/100. Referência: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Thm. 2.2, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf ; utilizamos o enunciado clássico da estimativa, ver também a Etapa 19. Com Erdős–Turán e K=floor(n^(1/4)), a discrepância em cada bloco é O(n^(3/4)) pelos três expoentes 3/4, 5/8+delta e 1/2+2delta+1/40. A soma da parte fracionária centrada é majorada pela discrepância integrada. Somando os blocos,

    C_m(q1,q2) = (h'/(m q1 q2)) log(B/A)
                  + O(n^(3/4) log(2n)).

Esta estimativa também vale para h' muito pequeno, pois o erro não é relativo a h'. Essa uniformidade permite ponderar pelo kernel W.

## 3. Crivo de pares com nível independente de delta

Para d0 livre de quadrados <=D0, a condição d0|a d é expandida por 1_{p|ad}=1_{p|a}+1_{p|d}-1_{p|a,p|d} para cada p|d0. Temos 3^omega(d0) parcelas. Assim a contagem com d0|a d é

    g(d0) (h'/m) log(B/A)
         + O(3^omega(d0) n^(3/4) log(2n)),
    g(p)=2/p-1/p².

O lema fundamental do crivo (T. Tao, 254A Notes 4, Lema 17, https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ ; enunciado conferido) permite tomar z0=D0^(1/s0) com s0 constante absoluta suficientemente grande e coeficientes superiores de módulo <=1. Como g é fixo de dimensão 2, o fator de densidade é O(1/log² n) por Mertens. Os pares de primos ambos >R sobrevivem ao crivo até z0 para n grande. Os erros totais são

    O(n^(3/4) log(2n) sum_{d0<=D0} 3^omega(d0))
      = O(n^(4/5) log³(2n)).

Usamos 3^omega(d0)<=tau_3(d0) e o somatório elementar de tau_3. Portanto, se N_m(J) conta os pares de primos p>=q>R com m p q em J (permitir p=q só aumenta a cota),

    N_m(J) << (h'/m) log(B/A)/log² n + n^(4/5) log³(2n)
             << delta h'/(m log n)+n^(4/5) log³(2n).

Aqui log(B/A)<=1.5delta log n+O(1/n), pois B<=n+1 e R+1>n^(1-1.5delta). O termo O(1/n) pode ser absorvido pelo resto. A constante principal é absoluta; não usamos o expoente c de rugosidade, nem um nível de crivo proporcional a delta.

## 4. Ponderação e soma dos cofatores

O kernel W>=0 da Etapa 15 tem superníveis intervalares e integral H. A representação por camadas W(l)=integral_0^||W||inf 1_{W(l)>v} dv, aplicada à cota uniforme de N_m(J), dá

    sum_{p>=q>R} W(m p q)
        << delta H/(m log n)+ ||W||inf n^(4/5) log³(2n).

Os conjuntos de supernível são intervalos em [X,b] e a integral dos seus comprimentos é H. A constante da primeira parcela não depende de ||W||inf; a segunda é o(H/log n) com W fixo.

Para m=1, o coeficiente de cada semiprimo é -log(pq). Multiplique por log b para obter O(delta H)+o(H).

Para m>1, por Etapa 20, só sobrevivem m primo, V<m<=b/R²<=n^(4delta) para n suficientemente grande. O coeficiente em módulo é log m. Logo a primeira parcela da cota ponderada, somada com log m, é

    << delta H/log n * sum_{p<=n^(4delta)} log p/p
       << delta² H + o_delta(H),

por Mertens (sum_{p<=y} log p/p=log y+O(1), ver https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html , Teorema 6.3.1). A soma dos restos é O_W(n^(4/5+4delta) log^4(2n))=o(H), pois delta<=1/100. Se m tiver dois ou mais fatores distintos, seu coeficiente é exatamente zero.

Isso prova o enunciado. Não se usou uma assíntota de pares de primos nem uma cota inferior de crivo. A conclusão é uma cota superior genuína para a massa negativa nesta região. Não demonstra positividade da soma completa.

## 5. Consequência

Escolhendo delta pequeno antes de fixar o kernel, a tolerância de crivo e c, podemos descartar com perda relativa arbitrariamente pequena toda a região de dois fatores primos grandes. Pelo resultado de sinal, todas as demais contribuições de triprimos são não negativas. As configurações de quatro fatores sem primo acima de R também são não negativas. As de quatro fatores com um primo acima de R e cofator triprimo excepcional, e as de cinco ou mais fatores, continuam sem estimativa suficiente. A cota não depende de que c seja comparável a delta, o que evita uma circularidade de escolha de parâmetros observada na Etapa 19.

Os testes locais verificam a expansão combinatória da divisibilidade com cofator m em aritmética exata, não as estimativas assintóticas de crivo ou de somas exponenciais. Veja Etapa 22. Main preservada e sem formalização Lean.
