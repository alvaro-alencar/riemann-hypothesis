# Etapa 110 — Cota pontual na fronteira superior dos núcleos semiprimos

13/12/2026. HEAD inicial c775e65f2ba58c379bc388ff47d289e5ed7396ef (109); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 51, 62, 70, 82, 93, 95–96, 108–109 (partes pertinentes). A etapa 109 controla o menor primo pequeno; aqui controlamos o extremo oposto, sem recorrer aos lemas assinados 105–108. Em lugar de Brun–Titchmarsh no intervalo potencialmente minúsculo do segundo primo, conservamos o primeiro primo na soma de discrepância e crivamos somente o segundo.

## 1. Resultado incondicional

X=n², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H em [0,1], zero fora. A(t) é o coeficiente centrado de Liouville da etapa 35. Para Q inteiro positivo arbitrário (inclusive móvel), 0<=eta<=1/10, seja

    T(n,eta;Q) = sum W(t)|A(t)|,

sobre X<t<(n+1)², (t,Q)=1, t=a² p q, p<q primos distintos, p>n^(1-eta). A decomposição é única, a pode conter fatores primos repetidos ou coincidentes com p,q. Seja C_Q=sum_{(a,Q)=1}1/a².

Para cada 0<sigma<1/52 fixo, provamos uniformemente em eta,Q,

    T(n,eta;Q)/H <= (2/sigma) C_Q eta + O_sigma(1/log n).       (1)

Em particular sigma=1/60 dá 120 C_Q eta + O(1/log n). Para eta fixa, levando n ao infinito antes de sigma subir a 1/52, resulta

    limsup_n sup_Q T(n,eta;Q)/(H C_Q) <= 104 eta.               (2)

Assim qualquer eta(n)->0 dá o(H) em TODAS as janelas, inclusive Q adaptativo. Em particular a região de menor primo p>=c n, para c>0 fixo (incluir extremos reduzindo c se necessário), custa O(H/log n). Isso é um majorante ABSOLUTO, não cancelamento assinado. Para eta fixa positiva não se obtém o(H). O núcleo de paridade par com p>n^.9 tem necessariamente exatamente dois primos: quatro implicariam t>n^3.6. Portanto (1) cobre toda a fronteira superior de E_Q. Não cobre os semiprimos de expoentes intermediários.

## 2. Coeficiente para semiprimos repetidos: sinal e melhoria do peso

Fixe sigma e 0<eps<=min(1/1000,(1/26-2sigma)/4). Retirar a>n^eps custa O(n^(1-eps+o(1))+n^(2/3+o(1)))=o(H/log n), uniformemente em Q,eta: conte H/a²+1 até a<=n^(2/3), e acima fixe m=t/a²=O(n^(2/3)); a está em intervalo de comprimento <=1. O peso por representação é n^o(1), pela cota elementar de divisor vezes log t. Nenhuma hipótese de distribuição de primos.

Para os a restantes, p,q>a e logo gcd(a,pq)=1. O agrupamento dos quatro divisores U,pU,qU,pqU (U|a², V=a²/U) dá exatamente

    A(a²pq)=sum_{U|a²} lambda(U) tau(log(U/V)),
    tau(x)=max(0,min(2log p,log(pq)-|x|)).

Isto segue da diferença alternada de quatro valores absolutos da etapa 108; verifica-se também diretamente em cada grupo com a identidade A=(1/2)sum_{d|t}lambda(d)|log(t/d²)|, válida para lambda(t)=+1. A função tau é 1-Lipschitz e tau(0)=2log p. Como sum_{U|a²}lambda(U)=1 e |log(U/V)|<=2log a,

    |A(a²pq)-2log p| <= 2 tau_div(a²) log a.                    (3)

Se q>=p a², todos os grupos estão no platô e A=2log p exatamente. Não se pode afirmar positividade para a geral: t=315=3²*5*7, com gcd(3,35)=1, tem exp(A)=49/81<1 (verificado também por razão exata). A soma absoluta em (1) usa (3), não sinal presumido. Como p>n^.9,

    |A(t)| <= c_a log p, c_a=2+2 tau_div(a²)log a/(.9 log n).
    sum_{(a,Q)=1} c_a/a² <= 2 C_Q + O(1/log n),

pela convergência absoluta de sum tau_div(a²)log a/a², que segue da cota de divisor. Assim o termo principal não carrega a perda constante de substituir todos os sinais por módulos no agrupamento.

## 3. Distribuição recíproca com o primeiro primo preservado

Ponha D=floor(n^sigma), K=floor(n^(1/26)), I=(n^(1-eta),n]. Para qualquer subintervalo J=(Y1,Y2] da janela, h=Y2-Y1, e l<=D², considere

    C_l = sum_{p primo em I} log p [
            floor(Y2/(a² p l))-floor(Y1/(a² p l)) ].

A soma conta cofatores múltiplos de l com peso log p, sem condição q>p, que será retirada somente no majorante positivo. Para cada extremo Y, as fases k Y/(a² l p), 1<=k<=K, têm parâmetro x=k Y/(a² l) entre n^(2-2eps-2sigma) e O(n^(2+1/26)). Em todo bloco diádico y<p<=y'<=2y, y<=n, temos y<=x^(3/5)/5 para n grande: 2-2eps-2sigma>5/3. Aplique Granville–Ramaré, Teorema 9, k do teorema igual a 2 (não confundir com a frequência k):

    |sum_{y<m<=y'} Lambda(m) e(x/m)|
       <= (50/3) y (x/y^(5/2))^(1/12) (log(16y))^(11/4).

A potência de y no lado direito é 19/24 positiva. Substituir y<=n e x<=O(n^(2+1/26)) dá O(n^(25/26)log^(11/4)n), pois 23/24+1/(26*12)=25/26. Remover potências próprias m=p^j, j>=2, custa O(sqrt(n)log² n) em cada bloco. Somar O(log n) blocos preserva O(n^(25/26+o(1))) uniformemente em a,l,eta,Y,k. Não há uso de Liouville em intervalos curtos ou RH.

A discrepância de Erdős–Turán vale também com pesos não negativos log p: para pesos racionais, replique cada fase com multiplicidade proporcional e divida pelo denominador comum; passe a pesos reais por continuidade das somas finitas. O termo de massa/K é O(n log n/K), e a soma das frequências com 1/k custa apenas mais log. Integrar indicadores de superníveis da parte fracionária, incluindo extremos por limites unilaterais, dá

    sum_{p em I} log p ({Y/(a²lp)}-1/2)=O(n^(25/26+o(1))).

Logo a diferença dos pisos satisfaz

    C_l = h/(a² l) sum_{p em I} log p/p + O(n^(25/26+o(1))).  (4)

A estimativa é uniforme no intervalo, inclusive se h pequeno. Ela não substitui a contagem dos pares primos por sua esperança; é distribuição de divisibilidade do cofator inteiro, a ser usada em crivo superior.

## 4. Crivo de apenas um fator e fechamento da cota

Os q físicos satisfazem q>n/a>D. Portanto são majorados pela forma quadrática de Selberg (sum_{i|q} xi_i)^2, com xi_i suportados em i<=D livres de quadrados e xi_1=1. Para qualquer inteiro q a forma é não negativa. Para completude, defina G(D)=sum_{r<=D}mu²(r)/phi(r), y_r=mu(r)/(phi(r)G(D)), xi_i=i sum_{i|r,r<=D}mu(r/i)y_r. A inversão dá xi_1=1 e

    sum_{i,j<=D} xi_i xi_j/[i,j]
       = sum_{r<=D} phi(r)y_r² = 1/G(D).

A igualdade usa gcd(i,j)=sum_{r|i,j}phi(r). Para i quadrado-livre a fórmula também dá |xi_i|=i/(phi(i)G(D)) sum_{k<=D/i,(k,i)=1}mu²(k)/phi(k)<=1: inclua em G todos os produtos kf, f|i, que são distintos e <=D. Se i não é livre de quadrados o peso é zero. A convolução de mu²(r)/phi(r) com a inversa de 1/r tem fatores locais 1+r^(-s)/(r(r-1))-r^(-2s)/(r(r-1)) no primo r; a soma absoluta dos coeficientes com peso 1+log índice converge e o produto em s=0 vale 1. Somar a função harmônica demonstra G(D)=log D+O(1).

Retire coprimalidade com Q em p,q e a condição q>p somente no majorante (mantenha (a,Q)=1). Expanda a forma quadrática e aplique (4) com l=[i,j]. O número de pares de pesos é <=D²; com |xi_i|<=1, segue

    sum_{p em I, q primo>D, a²pq em J} log p
      <= h/(a² G(D)) sum_{p em I} log p/p
                         + O(n^(25/26+2sigma+o(1))).

Não se retira a condição q>D antes de majorar; a forma quadrática inclui também q compostos e pequenos, todos com peso não negativo. Para recuperar W, use M=ceil(log n) subintervalos iguais e seus máximos. A soma superior de Darboux é 1+O(1/log n), pois W vem de um kernel Lipschitz; o número de subintervalos custa n^o(1). Multiplique por c_a da seção 2 e some a<=n^eps, (a,Q)=1. O erro total é O(n^(25/26+2sigma+eps+o(1)))=o(H/log n), já que c_a=n^o(1) uniformemente e a escolha de eps deixa folga positiva.

Por Mertens, sum_{p em I} log p/p = eta log n + O(1) uniformemente em eta (diferença de dois erros absolutos; intervalos vazios também permitidos). Juntando G(D)=sigma log n+O(1), a série em c_a e a cauda da seção 2, obtemos (1). Dividir por C_Q>=1 permite o supremo em Q e depois o limite sigma->1/52 para (2). Não se afirma que a constante 104 seja ótima; não há limiar efetivo calculado. Para eta(n)->0, basta sigma=1/60. Para p>=c n tome eta(n)=log(2/c)/log n quando 0<c<=1.

## 5. Fontes e testes

Conferidas visualmente nesta rodada: A. Granville e O. Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf ; P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem (1949), eq.(1.4) p.305, https://davidoffner.wordpress.com/wp-content/uploads/2016/06/selberg-elempnt1949.pdf . Consultado também Graham–Kolesnik, Teorema 2.2 p.8 (não necessário ao argumento final).

Código upper_semiprime_boundary_test.js executado em V8, sem serviço externo. Blob recuperado fd92f10ff2cc31e5deb32b72b618566b5200ed7a. Saída efetiva:

    {"identities":22877,"plateaux":4240,"nonplateaux":18637,"negative":711,"diagonals":21,"weights":252,"floorChecks":3199680,"sieveChecks":3150,"physical":2585}

Verifica (3) em razões BigInt exatas (a<=16, p>a, p<=73, p<q<=503), identidade exata no platô, 711 casos de sinal negativo, a diagonal ótima e o limite dos pesos para D=2..22, expansão dos pisos em janelas finitas e majorante positivo. Os pesos de log p no teste dos pisos são substituídos por pesos inteiros positivos 1+p mod 13 para testar a álgebra exata; não se testa a assíntota de discrepância. O exemplo 315 foi verificado em execução adicional de busca de contraexemplo com razões BigInt. Nenhum teste finito certifica os teoremas analíticos.

## 6. Saldo e limites

A etapa 109 removia a primeira âncora pequena; agora a faixa de expoentes do menor primo que se aproxima de 1 também tem massa absoluta o(H), incluindo fatores repetidos e módulo móvel. O argumento é independente do lema recíproco assinado 105–108, utiliza a discrepância de primos já explorada na 62, mas aqui com frequências, divisores do crivo e escalas móveis. Não há ganho suficiente para a faixa intermediária de expoentes, nem para os núcleos de quatro ou mais primos com âncoras grandes. O orçamento R_Q de quadrados próprios (etapa 82) não foi melhorado. Não houve certificação Lean, revisão independente ou estabelecimento de novidade científica. Não se prova Legendre nem RH. Apenas branch de pesquisa, sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
