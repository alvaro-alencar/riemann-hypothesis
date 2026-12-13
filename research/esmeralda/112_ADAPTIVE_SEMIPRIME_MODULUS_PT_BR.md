# Etapa 112 — Rigidez pontual do setor semiprimo sob módulo adaptativo

13/12/2026. HEAD inicial 7910761c289fe39f32c5ea05c168c34aebfc724c (111); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 52, 82, 109–111. A etapa 82 otimizou R_Q; aqui examinamos se a seleção adaptativa de Q pode retirar uma massa macroscópica do setor semiprimo positivo de E_Q. A resposta é negativa, com cota pontual e sem RH. Não se presume o lema recíproco assinado 105–108.

## 1. Resultados

H=2n+1, X=n², B=(n+1)², W(t)=30v²(1-v)², v=(t-X)/H, na janela aberta; A(t) como na etapa 35. Fixe D>0, Q inteiro positivo <=n^D, inclusive escolhido depois de observar a janela. Escreva

    F_Q(n) = sum_{t=a²pq, p<q primos, X<t<B, (t,Q)=1} W(t) A(t),
    U_Q(n) = sum_{X<pq<B, p<q primos, (pq,Q)=1} 2 W(pq) log p.

A decomposição por núcleo semiprimo é única, e U_Q é não negativa. F_Q é uma PARTE assinada de E_Q, não E_Q integral. Ponha L_Q=U_1-U_Q. Seja Q_*(n) o maior primorial <=n^D e z seu maior primo. Demonstramos:

    0 <= sup_{Q<=n^D} L_Q/H <= (4+o_D(1)) log log n/log n;       (1)
    sup_{Q<=n^D} (L_Q-L_{Q_*})/H <<_D 1/log n;                  (2)
    |F_{Q_*}-U_{Q_*}|/H <<_D 1/(log n log log n);               (3)
    0 <= (F_{Q_*}-min_{Q<=n^D}F_Q)/H <<_D 1/log n.             (4)

Em particular, min F_Q/H = U_1/H + O_D(log log n/log n) pontualmente. Não se afirma que U_1/H tenda a uma constante, que seja pequeno, ou que Q_* minimize exatamente F_Q. O ganho é excluir o módulo adaptativo como fonte de redução de ordem H neste setor específico. (1),(2) independem da discrepância recíproca; (3),(4) usam a estimativa positiva da etapa 110 e a massa negativa desprezível da 111, conforme indicado abaixo.

## 2. Quanto um módulo pode excluir de semiprimos livres de quadrados

Para pq físico com p<q, p<=n<q, e A(pq)=2log p. Se p|Q ou q|Q, o termo desaparece. Use a união dessas duas condições SOMENTE como majorante, sem contar a interseção duas vezes numa identidade.

Seja L=(log n)^3 e M=ceil(log n). Para p<=L, p primo fixado, aplique Brun–Titchmarsh (Montgomery–Vaughan, Teorema 2, módulo 1) em cada um dos M subintervalos iguais da janela de pq: o comprimento correspondente em q é h=H/(pM)>1 uniformemente. Majorar W por máximos nas partes, retirar q>p apenas no majorante e usar a soma superior de Darboux 1+O(1/M) dá

    sum_{q primo} 2log p W(pq) <= (4+o(1)) H log p/(p log n),

uniformemente em p<=L, pois log h=log n+O(log log n). Para os p|Q pequenos,

    sum_{p|Q,p<=L} log p/p
      <= sum_{p<=log n} log p/p + (log Q)/log n
      <= log log n + O_D(1),

pela forma de Mertens sum_{p<=x}log p/p=log x+O(1). Para p|Q, p>L, conte os q inteiros por H/p+1 e use a altura 15/8 de W. O custo inteiro é

    << H sum_{p|Q,p>L} log p/p + sum_{p|Q}log p
    <= O_D(H/log² n + log n).

Para q|Q, q>n, o número de p inteiros no intervalo é <=H/q+1<=4. Como log p<=log q, a perda nesta orientação é O(log Q)=O_D(log n). A estimativa cobre também módulos que contenham primos >n, sem supor que D seja pequeno. Isso demonstra (1), com uniformidade em Q sem união probabilística.

Para (2), todo pq excluído por Q mas não por Q_* tem algum fator r|Q com r>z. A diferença L_Q-L_Q* é <= a massa desses termos positivos (os termos excluídos só por Q_* têm sinal contrário). O TNP na forma theta(x)~x dá z~D log n: theta(z)<=D log n<theta(próximo primo), e a razão de primos consecutivos tende a 1. Repita o argumento anterior, substituindo a soma dos p pequenos por

    sum_{p|Q,p>z} log p/p <= log Q/z = O_D(1).

As orientações restantes custam o(H/log n) como antes. Isto prova (2). A escolha de módulos após a observação dos dados não contorna o argumento, que é determinístico para cada n e cada Q.

## 3. Camadas repetidas: majorante com a densidade quadrática retida

Da etapa 111, por agrupamento alternado dos quatro divisores em p,q (também quando p ou q divide a), temos

    |A(a²pq)| <= 2 tau_div(a²) log p.

Para qualquer Q positivo, provamos

    sum_{a>=2,(a²pq,Q)=1} W(a²pq)|A(a²pq)|
      << H sum_{a>=2,(a,Q)=1} tau_div(a²)/a²
           + O_J(H/log^J n)                                  (5)

para cada J>0 fixo, uniforme em Q. Todas as somas em p,q mantêm a janela e p<q. A cauda a>n^eps, eps=1/1000, é O_J(H/log^J n) pela contagem elementar da etapa 111, eq.(6): até n^(2/3), conte múltiplos de a² por H/a²+1; acima fixe m=pq e há no máximo um a no intervalo (n/sqrt m,(n+1)/sqrt m). Use tau_div(a²)<<a^(1/8) e o peso O(log n).

Para a<=n^eps e p<=n^.9, o intervalo de q tem comprimento H/(a²p) >> n^(.1-2eps). Brun–Titchmarsh, altura de W e Mertens dão, após retirar a coprimalidade de p,q SOMENTE no majorante,

    sum_{p<=n^.9, q primo, X<a²pq<B} log p
      << H/(a² log n) sum_{p<=n^.9} log p/p
      << H/a².

Para n^.9<p<=n, utilize a etapa 110, seção 4, com intervalo inteiro da janela, eta=.1, sigma=1/60, eps=.001. Em particular q>n/a>D_s=floor(n^sigma). A desigualdade de crivo estabelecida ali, com p preservado como primo e q crivado, dá

    sum_{n^.9<p<=n, q primo>D_s, X<a²pq<B} log p
      <= H/(a² G(D_s)) sum_{n^.9<p<=n} log p/p
          + O(n^(25/26+2sigma+o(1)))
      << H/a² + O(n^(25/26+2sigma+o(1))).

Aqui G(D_s)=log D_s+O(1). A entrada é a discrepância de Granville–Ramaré (Teorema 9, índice 2), usada na etapa 110 com parâmetro x=kY/(a² l), l<=D_s², 1<=k<=n^(1/26), Y=X ou B. Reconfiro y<=n<=x^(3/5)/5 para n grande, pois 2-2eps-2sigma>5/3; o expoente do majorante é 19/24+(2+1/26)/12=25/26. A expansão da forma de Selberg usa <=D_s² pares de pesos de módulo <=1. Assim o erro agregado ao somar tau_div(a²) sobre a<=n^eps tem expoente 25/26+2/60+eps+o(1)<1. Não usamos uma assíntota de pares primos; somente o majorante de 110, cuja cadeia completa de discrepância/crivo não foi reprovada formalmente nesta rodada. Multiplicar por 2 tau_div(a²) e pela altura de W, mantendo (a,Q)=1, prova (5).

Para Q_*, a série residual tem produto de Euler exato

    sum_{a>=2,(a,Q_*)=1} tau_div(a²)/a²
      = prod_{r>z primo} (1+r^-2)/(1-r^-2)^2 -1
      ~ 3/(z log z).

De fato o logaritmo do fator local é 3r^-2+O(r^-4), e o TNP por soma parcial dá sum_{r>z}r^-2~1/(z log z), como na etapa 82. Assim (5) dá (3), na mesma ordem que a cota de R_Q* (mas para outra soma, não melhora R_Q). Há também uma versão mais fraca INDEPENDENTE de 110: conte todos os múltiplos de a² por H/a²+1 até n^(2/3), use a mesma cauda acima desse corte e o peso 2tau_div(a²)log n. O resultado é O(H/log log n) para Q_*, suficiente para o limite o(H), mas não para a escala de (3).

## 4. Otimização do setor assinado

A etapa 111, eq.(2), prova uniformemente em Q que a massa negativa de F_Q é O_J(H/log^J n), J fixo. A entrada é elementar: acima de a>(log n)^K use a cauda de múltiplos, e abaixo desse corte A=P>0 se q>n; se q<=n então p>n/a² e o erro |A-2log p|<=2tau_div(a²)log a=o(log n) para K fixo (escolha o expoente arbitrariamente pequeno na cota de divisor). Não se exige que todos os termos sejam positivos em escala finita.

Portanto, para todo Q<=n^D,

    F_Q >= U_Q-O_J(H/log^J n)
        >= U_{Q_*}-O_D(H/log n)

por (2). Por (3), F_Q*<=U_Q*+O_D(H/(log n log log n)). Subtraia o mínimo (existe no conjunto finito de módulos inteiros positivos) para obter (4). A conclusão sobre U_1 segue de (1) e (3). As constantes podem depender de D fixo, não se permite D crescente arbitrariamente com n. A otimização de Q pode ter outros efeitos sobre E_Q, especialmente em núcleos com quatro ou mais primos; a presente conclusão não se transfere a eles.

## 5. Fontes, testes e decisão

Fontes primárias reconferidas visualmente: Montgomery–Vaughan, The large sieve (1973), p.121 Teorema 2, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305 eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, p.5 Teorema 9, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf . A desigualdade adaptativa é dedução acima, não uma citação desses autores.

Código adaptive_semiprime_modulus_test.js, corpo run efetivamente executado em V8 antes da publicação e recuperado identicamente após commit e81690c01dd463170340c6bb3d337d24e4127c3e, blob 87311c04b0afb8c40406fdd460d4a9843d1b3436. Saída:

    {"windows":111,"terms":11830,"squarefree":6933,"repeated":4897,"negative":399,"filters":11655,"pairChecks":9319,"unionChecks":11655,"ratioChecks":11830,"primorialChecks":11655}

São 111 janelas pares n=20,22,...,240, com 11.830 núcleos semiprimos físicos. Razões BigInt verificam exatamente A(pq)=2log p, a cota geral de divisor e os 399 sinais negativos. Para as identidades de união e diferença de perda frente ao primorial, usamos numerador inteiro do kernel e peso inteiro positivo 1+(p mod 17) em vez de log p; 105 filtros por janela, alguns repetidos e alguns fora do orçamento n² (as identidades de conjuntos não exigem orçamento). O primorial no teste usa D=2. Também se testam contagens elementares por p ou q. Não se testam as assíntotas ou constantes analíticas; execução V8, não execução independente em Node ou Lean.

Decisão: não buscar mais redução macroscópica do setor semiprimo pela escolha adaptativa de Q de tamanho polinomial fixo; ela é excluída por (1)–(4). A parte livre de quadrados U_1 é essencialmente inevitável para qualquer Q desse tamanho; ainda falta controlá-la pontualmente ou compensá-la pelos demais setores. Não se obteve E_Q/H<2, melhoria direta de R_Q, limiar efetivo, revisão independente, certificação Lean ou reivindicação de originalidade científica. Legendre e RH permanecem abertas. Apenas branch de pesquisa; sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
