# Etapa 170 — Crivo recíproco de testemunhas de meio cardinal na fronteira equilibrada

15/12/2026 (Brasília). HEAD inicial a019dbd90707ac2385bed496d02405696d42eadd (169); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base 34–35 confirmada ancestral (172 commits à frente, 0 atrás). Relidas 34–35, 38, 84–85, 87–92, 96, 122, 141, 146, 162–163, 168–169 (as seções relevantes). Decisão: aplicar a discrepância recíproca ao setor superior, onde o crivo elemento a elemento de 85/91/92 perde uma dimensão junto à fronteira. Sem RH; sem reivindicação de prioridade.

## 1. Resultado

H=2n+1, W=30v²(1-v)², v=(t-n²)/H no suporte. A(t) da etapa 35. Fixe inteiro m>=2 e epsilon>0. Denote M_m(n,epsilon;Q) a soma W(t)|A(t)| na janela aberta sobre t livre de quadrados com 2m primos distintos, todos >n^c, c=1/m-epsilon, (t,Q)=1. Defina

    B=4(2^(2m)-1), sigma=1/(16mB), epsilon0=sigma/(4m²),
    u=1/m+2m epsilon.

Para 0<epsilon<=epsilon0 FIXO,

    limsup_(n->infty) sup_Q M_m/H
      <= (u-c) [log(u/c)]^(m-1) / [(2m-1)(m-1)! sigma].    (1)

Em particular o majorante é O_m(epsilon^m) quando epsilon->0 após n->infty, em vez da ordem O_m(epsilon^(m-1)) da majorante geométrica 85/91/92. O ganho inclui os dois sinais e em particular o setor seis POSITIVO. Não se afirma uniformidade em m crescente nem em epsilon móvel. Para m=3, B=252, sigma=1/12096, epsilon0=1/435456. A faixa de validade explícita é estreita. A constante não pretende ser ótima; (1) não é cota inferior nem assíntota da massa.

## 2. Testemunhas com m fatores, não m-1

Como t<(n+1)² e os outros 2m-1 primos excedem n^c, cada fator p tem log p/log n <= 2-(2m-1)c+o(1)=1/m+(2m-1)epsilon+o(1)<u, para n grande (epsilon fixo). Portanto todos os primos físicos pertencem a I=(n^c,n^u].

Use o majorante combinatório |A(t)|<=2 binom(2m-2,m-1) log p_min, demonstrado em 84 por agrupamento das duas menores coordenadas num trapézio e cadeias simétricas no reticulado dos demais fatores. Cada cadeia tem no máximo dois termos ativos consecutivos e de sinais opostos, de modo que custa no máximo 2 log p_min. O número de cadeias é binom(2m-2,m-1).

Agora escolha QUALQUER subconjunto de m fatores e marque um deles como p. Escreva t=d p v', onde d é o produto dos outros m-1 escolhidos. Há m binom(2m,m) representações distintas (d,p,v'); cada log p>=log p_min. A razão entre o coeficiente da cota e a multiplicidade é exatamente 1/(2m-1). Logo

    |A(t)| <= 1/(2m-1) sum_(testemunhas d,p) log p.

Todos os fatores de v' também excedem n^c. A soma física é majorada por 1/(2m-1) vezes a soma de log p W(d p v') sobre d produtos não ordenados de m-1 primos distintos de I, p primo em I e v' rugoso acima de n^c. Relaxamos coprimalidade, distinção de p frente aos fatores de d, cardinalidade de v', e filtro Q somente na soma NÃO NEGATIVA. Não há duplicação não contabilizada: as testemunhas físicas têm multiplicidade exata; as adicionais só aumentam a soma. Diferentemente da 85/92, d p pode ser comparável a n, por isso crivar v' para cada d,p isoladamente não dá economia de potência. Agregamos p ANTES do crivo.

## 3. Discrepância e crivo

Fixe d<=n^v, v=(m-1)u. Para subintervalo J=(Y1,Y2] da janela, h=|J|, l<=D², D=floor(n^sigma), defina

    C_l(d)=sum_(p in I) log p [floor(Y2/(d l p))-floor(Y1/(d l p))].

Fonte primária A. Granville e O. Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Mathematika 43 (1996), 73–107, Teorema 9, preprint p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (página visualmente conferida nesta rodada). Com ordem r=2m, B=4(2^r-1), y<=x^(3/5)/5, y<=y'<=2y, dá

    |sum_(y<j<=y') Lambda(j)e(x/j)| << y^(1-(r+3)/(2B)) x^(1/B) log^(11/4)(16y).

Aplicar com x=j Y/(d l), 1<=j<=K=floor(n^k), k=3sigma, Y extremo de J. O domínio está garantido por 5u+3v+6sigma<6. A potência de y é positiva; a partição diádica permite limitar y por n^u. Retire potências próprias de primos com erro n^(u/2+o(1)). Pela discrepância de Erdős–Turán ponderada por log p e integração de partes fracionárias, como na 168–169 (incluindo extremos inteiros), resulta

    C_l(d)=h/(d l) sum_(p in I) log p/p
      + O_m(n^o(1)[ n^(u-k)
        + n^(u+(2-(r+3)u/2+k)/B) d^(-1/B) l^(-1/B)
        + n^(u/2)]).

O erro de truncagem é limitado pela massa total de log p dividida por K; na soma harmônica de frequências, sum_(j<=K) j^(1/B)/j <<_B K^(1/B). Os parâmetros são fixos. A fórmula conta divisibilidade de um cofator INTEIRO, não assume distribuição de pares de primos.

Use o crivo quadrático de Selberg de 84/168, com pesos xi_i de suporte i<=D, xi_1=1, |xi_i|<=1, sum xi_i xi_j/[i,j]=1/G(D), G(D)=log D+O(1). Como sigma<c, o quadrado vale 1 em v' físico e é não negativo em todos os demais inteiros. A expansão requer l=[i,j]. Retemos sum_[i,j<=D] [i,j]^(-1/B) <<_B D^(2-2/B) (escrevendo i=g a, j=g b e somando g^(-2+1/B)). Também sum_(d<=n^v) d^(-1/B) <<_B n^(v(1-1/B)); usar todos os inteiros d nessa cota de erro é lícito. Logo os erros após somar sobre d têm expoentes

    e1=v+u-k+2sigma,
    e2=v+u+[2-(2m+1/2)u+k]/B+(2-2/B)sigma,
    e3=v+u/2+2sigma.

Verificação analítica: m u<=1+sigma/2 pela escolha de epsilon0. Assim e1<=1-sigma/2. Como u>=1/m, 2-(2m+1/2)u<=-1/(2m); após dividir por B isto é <=-8sigma. Com k=3sigma segue e2<=1-11sigma/2+sigma/B<1-5sigma. Além disso e3<=1-1/(2m)+(5/2)sigma<1-1/(4m). O domínio de GR é 5u+3v+6sigma=(3m+2)u+6sigma<=3+2/m+[(3m+2)/(2m)+6]sigma<6. Finalmente c>sigma>0. Todas as desigualdades valem para m>=2. Os restos são o(H), inclusive somados por d, para cada m fixo.

## 4. Principal e comparação de ordem

A soma majorante sobre J é limitada por

    h/[(2m-1)G(D)] sum_(d) 1/d sum_(p in I) log p/p + o(H).

Integre os superníveis intervalares de W (ou Darboux superior com número fixo de partes seguido de refinamento). A média dos comprimentos é H, pois integral_0^1 w=1; os erros uniformes em J não acumulam um número crescente de partes. Por Mertens ponderado, sum_(p in I) log p/p=(u-c) log n+O(1) e sum_(p in I)1/p=log(u/c)+o(1). Os d são produtos não ordenados distintos, portanto sum_d 1/d<= (sum_(p in I)1/p)^(m-1)/(m-1)!. Como G(D)~sigma log n, segue (1), uniformemente em Q por positividade.

Na 85, J_m(c) é integral de m-1 dimensões com u_i>=u_0>=c, 2u_0+sum_i u_i<=1. Substituir u_i=c+epsilon x_i transforma o domínio num simplex fixo de dimensão m-1 (com ordem parcial), de volume positivo e finito, e os denominadores tendem a 1/m. Logo J_m(1/m-epsilon)=Theta_m(epsilon^(m-1)); o mesmo vale para a majorante da 92, cujo denominador do crivo fica comparável a constante positiva nessa fronteira. A nova potência adicional vem de contar uma coordenada prima extra com discrepância agregada, não de supor independência dos fatores físicos. Não se conclui que a massa verdadeira tenha essa ordem. A constante e faixa estreita tornam o ganho local; não resolve a região intermediária onde a massa pode ser de ordem H.

## 5. Testes executados

Código balanced_half_witness_170.js, corpo run efetivamente executado duas vezes em V8, resultados idênticos:

{"budgets":7007,"weights":2000,"subsetTerms":2182400,"physical":400,"physicalTerms":68000}

Orçamentos racionais exatos com BigInt em m=2,...,8, 1001 valores de epsilon entre zero e epsilon0 por m (zero testa somente os orçamentos); 2000 vetores artificiais de pesos positivos inteiros, m=2,...,6, com enumeração dos subconjuntos e da multiplicidade marcada. 400 produtos físicos de primos distintos, m=2,...,5, escolhidos de lista fixa com gerador determinístico, verificação de exp(A) como razão exata de BigInts e comparação da cota de testemunhas. Produtos podem repetir-se; não são uma amostra de janelas com rugosidade assintótica. Nenhum teste certifica GR, Mertens, os limites ou Lean.

## 6. Limites e decisão

A cota é incondicional quanto a RH e reutiliza o crivo explícito e o majorante combinatório já demonstrados nas etapas 84 e 168–169. Não foi revalidado todo o projeto por revisor independente. A tentativa de usar testemunhas de m fatores com o crivo individual tem obstáculo concreto: perto da fronteira dp~n na escala logarítmica, comprimento H/(dp) sem potência fixa; seu erro D² não é absorvido pelo número de testemunhas. A agregação recíproca recupera um nível n^sigma para m fixo, ao custo de ordem alta no teorema. Próxima direção: ampliar o domínio dos m fatores por partições assimétricas, ou usar bilinearidade para reduzir o custo da alta ordem. Nenhuma melhora de R_Q, da desigualdade global E_Q/H<2, limiar efetivo, revisão independente ou certificação Lean. Legendre e RH continuam abertas. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
