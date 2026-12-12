# Etapa 80 — Marginais assinadas simultâneas após crivo rugoso de potência fixa

12/12/2026. HEAD de partida lido e confirmado: 7f471dfe8a5343b3c512855039081a7f7a228fc2. Lidas 77–79, 47–49, 35, 65–66. Resultado dedutivo da estimativa L1 da etapa 77, dependente do lema analítico interno da etapa 65, não reprovado independentemente aqui. Sem hipótese de RH. A eliminação escalar com tolerância fixa e corte polinomial JÁ existia nas etapas 47–48, para Q=1 e com expoente maior. O ganho aqui é controlar SIMULTANEAMENTE as marginais assinadas de divisores na medida fisicamente rugosa, com coeficientes arbitrários e Q crescente. Não se reivindica prioridade científica.

## 1. Enunciado

Conserve X=n², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H em [0,1], zero fora. Na janela aberta, A_j(t)=sum_{d|t,d<=n} mu(d)L_j(t,d), L_0=1, L_1=log(t/d²). Ponha delta=10^(-7), R=n^(delta/2) e

    B_j(D,Q)=sum_{D|t,(t,Q)=1} mu²(t) W(t) A_j(t).
    B_j^z(D,Q)=sum_{D|t,(t,Q)=1,P^-(t)>z} mu²(t) W(t) A_j(t).

Para inteiro K suficientemente grande (absoluto), defina

    c_K=delta/[2(4K+6)], z=n^c_K,
    T_K=c_K^(-8) B^(2K+1)/(2K+1)!,

onde B>0 é constante absoluta. Para j=0,1, uniformemente em 1<=Q<=n^delta, vale, com constantes absolutas C,c>0,

    sum_{1<=D<=R} |B_j^z(D,Q)-B_j(D,Q)|
      <= C H (log n)^(j-1) T_K + O(H exp(-c sqrt(log n))).       (1)

Consequentemente,

    sum_{2<=D<=R} |B_j^z(D,Q)|
      <= C H (log n)^(j-1) T_K + O(H exp(-c sqrt(log n))).       (2)

Primeiro fixe K, depois tome n suficientemente grande. T_K tende a zero fatorialmente, apesar do custo polinomial c_K^(-8). Assim para qualquer tolerância eps>0 existe c_K>0 FIXO tal que o limsup das duas normas, divididas por H (log n)^(j-1), é <=eps, uniformemente em Q. Para j=0 a escala é H/log n, e para j=1 é H. Não se afirma erro o(H) a c_K fixo para j=1, nem limiar numérico efetivo. Para D com fator <=z, B_j^z(D,Q)=0; o enunciado inclui esses D sem custo adicional relevante.

## 2. Truncamento multiescala e telescopagem orientada

Use os blocos disjuntos P_i={p primo: z_(i+1)<p<=z_i}, z_i=z^(2^(-i)), i>=0. Há apenas finitos blocos não vazios. Seja r_i(t)=# {p em P_i:p|t}, chi_i(t)=1_{r_i(t)=0}, k_i=2(K+i) e

    U_i(t)=sum_{m=0}^{k_i} (-1)^m binom(r_i(t),m).

Bonferroni ou a identidade de soma binomial parcial dá

    0<=chi_i<=U_i<=2^r_i,
    0<=U_i-chi_i<=binom(r_i,k_i+1).

Defina U=prod_i U_i e chi=prod_i chi_i=1_{P^-(t)>z}. A expansão U(t)=sum_{a|t} lambda_a tem coeficientes lambda_a em {-1,0,1}, pois cada divisor tem uma decomposição única pelos blocos; lambda_1=1. O suporte é <=R, já que

    sum_{i>=0}(k_i+1)2^(-i)=4K+6,
    z^(4K+6)=R.

A diferença é estimada com uma telescopagem na ordem DOS BLOCOS GRANDES PARA OS PEQUENOS:

    U-chi = sum_i (prod_{l<i} U_l)(U_i-chi_i)(prod_{l>i} chi_l)
          <= sum_i (prod_{l<i} U_l) binom(r_i,k_i+1) 1_{P^-(t)>z_(i+1)}.

Em cada parcela, o inteiro ainda é fisicamente rugoso abaixo do limite inferior do bloco corrente. É essencial não substituir esse último indicador exato por um limite trivial. A desigualdade acima é para a diferença NÃO NEGATIVA entre os pesos, não para a massa assinada B_j.

## 3. Controle L1 da expansão truncada sem perda no número de D

Trate primeiro D livre de quadrados com P^-(D)>z, incluindo D=1 por convenção. Os demais D não livres de quadrados têm B_j=B_j^z=0. Para os D admissíveis, a expansão fornece

    B_j^U(D,Q)=sum_a lambda_a B_j(aD,Q).

A fatoração aD é única na família: a contém somente primos <=z, D somente primos >z. Portanto, mesmo depois de tomar módulos e somar em D, nenhum inteiro aD aparece duas vezes. Como a,D<=R, temos aD<=n^delta. Logo pela etapa 77,

    sum_{D admissíveis} |B_j^U(D,Q)-B_j(D,Q)|
       <= sum_{D admissíveis,a>1} |B_j(aD,Q)|
       <= sum_{2<=d<=n^delta}|B_j(d,Q)|
       << H exp(-c sqrt(log n)).

Para D>1 que não sejam rugosos, B_j^z(D,Q)=0 e a soma das diferenças é diretamente uma subsoma da mesma norma L1. Não é preciso dividir o erro por quantidade de padrões nem escolher sinais antecipadamente.

## 4. Erro físico simultâneo: Shiu aplicado AO COFATOR rugoso

A soma, em D admissíveis, dos erros da substituição chi por U é limitada por

    sum_t mu²(t) |W(t) A_j(t)| (U(t)-chi(t)) * # {D admissível:D|t}.

Remova a condição (t,Q)=1 apenas neste majorante positivo. Como |W|<=15/8, |A_j(t)|<< (log n)^j 2^omega(t), a multiplicidade de D é <=2^omega(t) e prod_{l<i} U_l<=2^omega(t), a contribuição da parcela i da telescopagem é

    << (log n)^j sum_{X<t<X+H, mu²(t)=1,P^-(t)>z_(i+1)}
             8^omega(t) binom(r_i(t),k_i+1).

A potência 8 contabiliza os três fatores 2 (kernel, número de marginais, truncamentos dos blocos maiores). Expanda a binomial em testemunhas b|t, b produto de exatamente m_i=k_i+1 primos de P_i. Cada testemunha b<=R. No suporte livre de quadrados, t=bv implica (b,v)=1 e 8^omega(t)=8^m_i * 8^omega(v). O cofator v permanece rugoso abaixo de y_i=z_(i+1). Retire a liberdade de quadrados e a coprimalidade do cofator apenas para obter uma cota positiva. Assim a parcela acima é

    << (log n)^j 8^m_i sum_b
       sum_{X/b<v<(X+H)/b} f_{y_i}(v),

    f_y(v)=8^omega(v) 1_{P^-(v)>y}, f_y(1)=1.

A função f_y é multiplicativa não negativa, com f_y(p^a)<=8^a e, para todo s>0, f_y(v)<=8^omega(v)<<_s v^s, uniformemente em y (separe os finitos primos com p^s<8). Aplique Shiu com módulo 1, classe 0, alpha=beta=1/4, x=(n+1)^2/b, h=H/b. Como b<=n^(delta/2), uniformemente h>x^(1/4) para n grande e h<=x; log x é comparável a log n. As constantes e o limiar de Shiu independem de y, b e K pelas hipóteses uniformes verificadas. Pelo segundo teorema de Mertens para primos,

    exp(sum_{p<=x} f_y(p)/p) << (log x / log max(2,y))^8.

Aqui 1<y_i<=z<n, inclusive no último bloco. Logo

    sum_{X/b<v<(X+H)/b} f_{y_i}(v)
       << H/(b log n) (2^(i+1)/c_K)^8.

Os recíprocos dos primos de cada bloco têm soma <=M absoluta, por Mertens, pois log z_i/log z_(i+1)=2 (e os extremos pequenos são limitados). Portanto

    sum_b 1/b <= M^m_i/m_i!,

e a soma dos erros físicos sobre TODOS os D é

    << H (log n)^(j-1) c_K^(-8)
       sum_{i>=0} 2^(8(i+1)) (8M)^(2K+2i+1)/(2K+2i+1)!.

Escolha B>=max(1,8M). A razão de termos consecutivos na série majorante é
2^8 B²/[(2K+2i+2)(2K+2i+3)], <=1/2 para K suficientemente grande, uniformemente em i. A série é O(B^(2K+1)/(2K+1)!). Todas as constantes são absolutas, não crescem multiplicativamente com a quantidade de blocos. Isso prova o erro físico de (1). Com a seção 3 e a etapa 77 obtém-se (1) e (2). Stirling, ou a razão de termos consecutivos, mostra T_K->0. O ganho depende crucialmente da aplicação de Shiu aos cofatores ainda rugosos; usar o momento não condicionado das etapas 78–79 destruiria o orçamento a c_K fixo.

## 5. Consequências, comparação e limites

Para j=1 a parcela D=1 de (1) implica, por pareamento da etapa 35 (primos da janela >z, compostos livres de quadrados de paridade ímpar têm A_1=0),

    limsup sup_{Q<=n^delta} |E_Q^sf-E_{Q,P^->n^c_K}^sf|/H <= C T_K.

O número de fatores primos residuais é agora limitado por floor(2/c_K)+1, constante para tolerância fixada. Mais importante, (2) dá a mesma tolerância para a soma de módulos das marginais assinadas da parcela rugosa com divisor imposto D>1, simultaneamente até n^(delta/2). Em particular, vale para coeficientes arbitrários de módulo <=1, não apenas para pesos separáveis em fatores primos. Para j=0 o orçamento correspondente é H/log n. A eliminação escalar com c fixo já foi obtida na etapa 48 para Q=1 com nível maior e melhor constante de fronteira. Esta etapa não a substitui; é uma extensão para marginais condicionadas e Q crescente a partir da etapa 77, com nível deliberadamente menor. Não equivale à variação total de TODOS os padrões de fatores <=n^c_K, nem ao cancelamento separado de cada classe de omega.

Não se obteve uma cota superior independente do resíduo par menor que 2H; nenhuma melhora na cota de quadrados próprios. As marginais não capturam diretamente produtos cujos fatores excedem R. O resultado é condicionado à validade matemática da etapa 77 e do lema da etapa 65, não à RH; a prova externa de Shiu é incondicional. Sem revisão independente, formalização Lean, limiar efetivo ou comprovação de originalidade. Legendre e RH continuam em aberto.

## 6. Fontes e testes

P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161, https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/ (registro primário e prévia textual consultados, não leitura integral do original). Conferido visualmente o Teorema A, p.1 de P. Pollack, Nonnegative multiplicative functions on sifted sets, and the square roots of -1 modulo shifted primes, https://www.pollack-math.net/brunmultiplicative4.pdf, DOI 10.1017/S0017089519000041, que reproduz enunciado e dependência das constantes de Shiu. Mertens é a entrada clássica já documentada na etapa 79; não se alega uma nova leitura integral do original nesta rodada.

O corpo de run do arquivo conditioned_rough_marginals_test.js foi realmente executado em V8 antes de publicar c9e67fa8ad37acfa98c8c5dc7817dcebecf5106b. Resultado:
{"syntheticStates":3600,"blockTelescoping":295770,"witnessFactorizations":29180,"windows":41,"windowConfigurations":1230,"marginalExpansion":9840,"l1Bounds":2460,"supportUniqueness":81016,"rationalBudgets":1300}.
As 41 janelas n=25,28,...,145 foram fatoradas; usaram-se Q=1,6,35, ambos j e cinco vetores de truncamento, incluindo cortes zero para exercitar as exceções. BigInt para Bonferroni, telescopagem, fatores 8, expansão das marginais, dualidade por módulos e orçamento do suporte; W com denominador comum omitido e log substituído por peso completamente aditivo inteiro p%13+1. Os blocos e divisores finitos são artificiais, escolhidos para testar identidades, e não pretendem reproduzir a escala assintótica de c_K ou provar Shiu. Os testes não certificam a etapa 77 ou a prova analítica. Decisão metodológica: retornar ao crivo multiescala das etapas 47–48, mas com telescopagem orientada e Shiu no cofator, transferindo a norma L1 da etapa 77 para marginais fisicamente rugosas. Sem merge, PR upstream, build remoto oneroso ou despesa externa iniciada.
