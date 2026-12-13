# Etapa 121 — Crivo de duas âncoras ímpares e fronteira quase linear

13/12/2026. HEAD inicial 6165a36c5c780a1bf6eec6278101f89f43318aff (120); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38,65,84,86,88,89,91–92,94–96,105,107–109,111,119–120. A etapa 109 pagava uma constante exponencial em 1/beta ao remover a primeira âncora pequena; isso deixava somente uma economia delta^kappa com kappa pequeno. Decisão: aproveitar o crivo com testemunhas de 91 mesmo quando há fatores repetidos, e preservar o fatorial no erro do crivo graduado de 107. Ganho pontual, não mera estimativa de frequência. A seção 2 é incondicional, independente dos lemas recíprocos; a conclusão assinada global reutiliza 105–108 e 109(3), sem revisão independente integral. Nenhuma entrada RH.

## 1. Enunciados

H=2n+1, X=n², W(t)=30v²(1-v)² para v=(t-X)/H em (0,1), zero fora, A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²). Escreva t=a²B com B livre de quadrados e omega(B)=2m>=2 (os quadrados não pertencem à janela aberta). Sejam p<q os dois menores primos de B, não necessariamente os menores primos de t. Para 2<=Z<=Y<=n+1 denote por T(n,Z,Y;Q) a soma de W(t)|A(t)| sobre omega(B)>=6 par, p<=Z, q>Y, (t,Q)=1.

Uniformemente em n,Z,Y e Q inteiro positivo arbitrário,

    T(n,Z,Y;Q)/H
       << log Z log(2n)/(log Y)^2
          + log^3(2n) log(2Y)/sqrt(Y).                         (1)

A mesma conclusão vale com omega(B)>=6 substituído por >=6 nos cortes adicionais que apenas retiram termos. Para omega(B)=4 não se inclui esse setor no enunciado de (1); a seção 3 resolve-o por uma testemunha diferente, com a mesma ordem. Portanto (1) também vale para omega(B)>=4 par. Para n em [N,2N), Z=N^delta, Y=N^beta, 0<delta<=beta fixos, a cota do setor superior misto é O(delta/beta²)+o(1). Compare com 2^(3/beta) delta/beta da etapa 109.

Para Q=1 ou primorial fixo, E_{p,q;Q} é a soma assinada por duas âncoras da 108. Usando os lemas internos 105–108 e a cota semiprima 109(3), para c fixo positivo suficientemente pequeno,

    limsup_{N->infty} sup_{N<=n<2N}
         sum_{p<=N^c,q>p} |E_{p,q;Q}(n)|/H
       << c [log(1/c)/log log(1/c)]².                           (2)

Constantes absolutas para Q=1; o argumento da 108 vale para primorial fixo sob as mesmas condições, e a cota semiprima é dominada por Q=1. A versão squarefree de (2) para Q=1 segue aplicando as entradas de 107 em vez de 108. Isto implica O_epsilon(c^(1-epsilon)) para todo epsilon>0 fixo, contra c^kappa da 109/120. Não é O(c) nem cota o(H) quando c>0 fixo. Não se afirma uma taxa uniforme em n para c móvel a partir de um limsup de c fixo.

## 2. Extender a cota por cadeias aos expoentes repetidos

Se t=a²B, escreva e_l=v_l(a), epsilon_l=1_{l|B}. Para cada l|B, agrupe os expoentes dos divisores em pares (2j,2j+1), 0<=j<=e_l; para os outros l escolha cada expoente separadamente entre 0 e 2e_l. Cada grupo contém um cubo de 2m bits correspondentes aos primos do núcleo, com um sinal externo fixo. O número de grupos é

    prod_{l|B}(e_l+1) prod_{l not| B}(2e_l+1) <= d(a²).

Não se supõe gcd(a,B)=1. Agrupando os bits de p,q, a segunda diferença da parte positiva é tau(x)=max(0,min(2 log p,log(pq)-|x|)), em que x é o argumento deslocado pela escolha do grupo. Os bits restantes formam o reticulado de 2m-2 índices, decomposto em cadeias simétricas saturadas (de Bruijn et al., 1951, Teorema 2). Cada cadeia tem passos de tamanho >=2 log q na variável x e o suporte aberto de tau tem largura <=4 log q. Logo no máximo dois termos consecutivos da cadeia são não nulos, e eles têm sinais opostos. Cada cadeia contribui em módulo <=2 log p, independentemente do deslocamento. Existem binom(2m-2,m-1) cadeias. Portanto

    |A(t)| <= K_m d(a²) log p, K_m=2 binom(2m-2,m-1).         (3)

Esta melhoria da constante 2^(2m-1) da 109 é importante por manter uma razão combinatória limitada quando m cresce.

Para m>=3 considere os divisores d=pq prod_{l in U} l de B, U de cardinalidade m-3 no conjunto dos 2m-2 primos restantes. Chame-o bom se dq<=sqrt(B). Escolha dois subconjuntos disjuntos U,V uniformemente entre pares ordenados dessa cardinalidade. Restam exatamente quatro primos, cada um >=q; logo

    d_U d_V = B pq/(produto dos quatro restantes) <= B/q².

Ao menos um é bom. Cada marginal é uniforme, assim há >=binom(2m-2,m-3)/2 bons. Inclui m=3, U=V vazio. A razão de K_m para essa multiplicidade é <=4m(m+1)/((m-1)(m-2))<=24. A condição física é a*d*q<=sqrt(t)<n+1. O cofator B/d tem todos os primos >q, mesmo que algum deles divida a.

Logo por positividade,

    T <= 24 sum_a d(a²) sum_d log p
                         sum_{v:P^-(v)>q} W(a² d v),          (4)

d livre de quadrados de m-1>=2 fatores, p seu primeiro, q seu segundo, p<=Z<=Y<q, a*d*q<=n+1. Podemos retirar paridade, liberdade de quadrados de v, e o filtro Q apenas neste majorante não negativo. Cada d determina o setor m, de modo que não há erro multiplicado pelo número de setores. Aplicar o crivo de Selberg explicitamente deduzido em 84 e reconferido em 109, com D=floor(q^(1/4)), dá

    sum_v W(a² d v) <= H/[a² d G(D)] + O(D²),
    G(D)=sum_{e<=D} mu²(e)/phi(e)=log D+O(1).

A prova conta múltiplos de [e,f] em cada supernível intervalar de W, erro <=1, pesos do crivo de módulo <=1. A integral dos comprimentos dos superníveis é H e a altura é 15/8, logo a constante do termo de erro é absoluta. G(D)>>log q para q>=2 (inclusive os pequenos, por positividade). Para o erro agregado, em P<q<=2P, há <=(n+1)/(aP) inteiros d, independentemente de m, e log p<=log q. Como d(a²)<=d_3(a) (verifique os fatores 2e+1 <= (e+1)(e+2)/2),

    sum_{a<=n+1} d(a²)/a <= (1+log(n+1))³.

Dividir o erro por H e somar P=2^j Y dá O(log³(2n) log(2Y)/sqrt(Y)). Não foi necessário truncar a: a margem a*d*q<=n+1 economiza exatamente um a no erro.

No principal, sum_a d(a²)/a²=zeta(2)^3/zeta(4)<infinito. Fixados p,q, a soma de 1/d sobre todos os números de fatores m>=3, relaxada a restrição de produto, é <=(pq)^(-1) prod_{q<l<=n+1}(1+1/l). Por Mertens, o produto é <<log(2n)/log q, e

    sum_{p<=Z} log p/p << log Z,
    sum_{q>Y} 1/[q log² q] << 1/(log Y)^2.

Estas duas consequências seguem da eq.(1.4) de Selberg 1949 por soma parcial; para a última, as bandas Y^(2^j)<q<=Y^(2^(j+1)) têm massa de recíprocos O(1) e o peso adicional decai como 4^-j. Isso prova (1) para todos m>=3, incluindo sobreposições entre a e B. Sem número fixo de fatores.

## 3. Setor de quatro fatores: usar apenas a primeira âncora

Quando m=2, (3) dá K_2=4. Escreva B=p v, v com três primos >Y quando q>Y. Como p<=Z<=Y, usamos D=floor(Y^(1/4)) em crivo unidimensional do cofator v. Para truncar a, a>n^epsilon custa o(H) para cortes fixos pelo argumento da 109. Para obter a mesma cota uniforme finita de (1) não é preciso recorrer a esse o(H): em vez disso, escolha a testemunha d=p e observe que B>=p q³>=p² q², logo a*p*q<=sqrt(t)<n+1. Em particular a*p*Y<n+1. Aplique crivo com D=floor(Y^(1/4)), ignorando a condição adicional de três fatores no majorante. O erro somado sobre p<=min(Z,(n+1)/(aY)) é <=C(n+1) d(a²) log(2Y)/(a sqrt(Y)) por a, normalizando como na seção 2. No principal, a soma de log p/p é <<log Z, o fator 1/G(D)<<1/log Y. Como Y<=n+1, isso é <=C log Z log(2n)/(log Y)^2. Concluímos (1) incluindo m=2 (quatro fatores). O caso de dois fatores (m=1) é distinto, usa 109(3) com Q=1 para majorar o módulo por inteiro e fornece O(c) no corte p<=N^c. Não se afirma (1) para esse caso.

## 4. Melhorar o erro de Bonferroni: conservar k!

Nas etapas 107–108, o crivo graduado para p<q<=N^beta usa os blocos (q^(2^(-j-1)),q^(2^(-j))], r_j número de divisores primos de UV no bloco, k_j=k0+2j, k0=2 floor(eta log N/(8 log q)), eta=10^-4. P_j=sum_{i<=k_j}(-1)^i binom(r_j,i) >=1_{r_j=0}. O produto A=prod P_j majora I=prod 1_{r_j=0}, com erro <= B=sum_j binom(r_j,k_j) prod_{i!=j} P_i. Nesta seção A e B são os polinômios do crivo, não o peso A(t) nem o núcleo B das seções anteriores. O orçamento de divisores e<=N^eta permanece exatamente o mesmo: não aumentamos k_j.

Na álgebra dos principais multiplicativos g(l)=2/l-1/l², escreva M_j=sum g(l)<=K e V_j=prod(1-g(l))>=v0>0 por Mertens em cada bloco. A independência aqui é só a avaliação algébrica em Bernoullis, não a distribuição dos inteiros físicos. Escreva T_j=E binom(r_j,k_j), U_j=E P_j. Então V_j<=U_j<=V_j+T_j e

    T_j/V_j <= v0^-1 K^k_j/k_j! <= exp(-k_j log k_j/2)

para k0 suficientemente grande. A última desigualdade segue de k! >= (k/e)^k (por integração de log x) e redução do corte máximo beta0 para uma constante suficientemente pequena. Na 107 esse fatorial foi relaxado para exp(-2 k_j). Agora como k_j=k0+2j, a soma de T_j/V_j é <<exp(-k0 log k0/2), pois k log k cresce ao menos linearmente para k>=2. Pelo produto de 107,

    E B <= V(q) (sum T_j/V_j) prod(1+T_j/V_j)
        << V(q) exp(-b (log N/log q) log(log N/log q)),      (5)

V(q)=prod_{l<=q}(1-1/l)^2. Aqui k0>=eta log N/(8 log q) e log k0>= (1/2)log(log N/log q) para beta0 suficientemente pequeno; b>0 absoluto (pode-se reduzi-lo). O produto extra é limitado por exp(sum T_j/V_j).

Nada muda nas expansões de divisibilidade, no tamanho dos coeficientes, na contagem de grandes quadrados nem no lema de discrepância assinado das 105–108. Em particular seus restos de potência continuam o(H) para beta<=beta0 fixa e para todas as janelas do bloco. A conclusão DEPENDE da validade desses lemas internos. Em 108, o filtro adicional dos primos de g e a expansão de liberdade de quadrados são em conjuntos disjuntos e seus principais custam <=C, como demonstrado ali; a soma 1/(guv)^2 converge. A integração das camadas de tau fornece 2 log p log q; a soma em p usa sum log p/p<<log q. Substituir somente a cota do erro do crivo por (5) deixa o erro normalizado

    << sum_{q<=N^beta} (1/q) exp(-b (log N/log q) log(log N/log q)) + o(1)
    << exp(-b' beta^-1 log(1/beta)) + o(1).                  (6)

Para o último passo, agrupar q em (N^(beta/2^(j+1)),N^(beta/2^j)], com massa de recíprocos O(1), e somar a série dominada pela primeira parcela; reduzir b' se necessário. Isto melhora 107/108 para os dois cortes pequenos, sem alteração de seus orçamentos analíticos. Não se deduz o(H) para beta fixo.

## 5. Otimizar a retirada da primeira âncora e consequências

A soma dos módulos por par com p<=N^c, q<=N^beta é dominada por (6). Para q>N^beta, a contribuição de omega(B)>=4 é dominada por (1) (não houve perda de sinal no setor pequeno). A de omega(B)=2 é O(c) no limsup pela 109(3), com Q=1 como majorante positivo. Portanto

    limsup sup_n (1/H) sum_{p<=N^c,q>p} |E_{p,q;Q}|
        << exp(-b' log(1/beta)/beta) + c/beta² + c

quando 0<c<=beta<=beta0 fixos. Ponha L=log(1/c), beta=b' log L/(4 L). Para c suficientemente pequeno, c<beta<=beta0 e b' log(1/beta)/beta>=2 L. Assim o primeiro termo é <=c², o segundo é O(c L²/(log L)²), e obtemos (2). A versão squarefree usa o mesmo cálculo com 107 em lugar de 108; não se retira uma parte de uma soma assinada. Isso permite pagar uma fronteira menor em cada janela no argumento da etapa 120(6). As constantes não foram efetivadas, e não concluímos que todo o setor remanescente tenha contribuição abaixo de 0.4H. Em particular o crivo do setor misto não controla q grande se o primeiro primo também for grande. Não se melhora R_Q, o termo separado de quadrados próprios da 35.

## 6. Testes efetivos, fontes e limites

O corpo run de near_linear_odd_anchor_test.js foi efetivamente executado em V8; a execução antes da escrita utilizou o mesmo algoritmo da exploratória (apenas comentários retirados). Crivo SPF até 512², todas as janelas n=128,...,511 (384); 144 inteiros físicos elegíveis, e 80 configurações adicionais de seis, oito ou dez primos, com expoentes pares e ímpares (configurações podem repetir-se). 70 dos 224 casos têm a>1, em 65 há gcd(a,B)>1. A comparação |A(t)|<=K_m d(a²)log p usa razões exp(A) por BigInt e produto de primos, não logs aproximados. O agrupamento por valorações usa adicionalmente proxies inteiros aditivos de log p para uma verificação exata do cubo. A construção de cadeias simétricas é testada inclusive com deslocamentos arbitrários. A multiplicidade das testemunhas é verificada por produtos inteiros, inclusive a*d*q<=n+1 nas janelas reais. A álgebra do crivo foi testada em blocos finitos de primos com g(l) racional exato, convolução de Bernoullis e BigInt; não se simula independência de divisibilidade real. O teste do otimizador usa ponto flutuante em parâmetros artificiais de b' e L, sem estimar constantes desconhecidas. Nenhum teste pretende demonstrar as assíntotas ou o lema recíproco.

Saída efetiva:
{
  "cases": 224,
  "repeated": 70,
  "overlap": 65,
  "divisors": 53728,
  "goodWitnesses": 1061,
  "physical": 144,
  "chainsTested": 351,
  "shiftedCases": 480,
  "groupedCases": 224,
  "probabilityBlocks": 72,
  "bonfChecks": 375,
  "productChecks": 1,
  "optimizationChecks": 12
}

Fontes primárias consultadas nesta rodada:
- N. G. de Bruijn, C. van Ebbenhorst Tengbergen, D. Kruyswijk, On the set of divisors of a number, Nieuw Archief voor Wiskunde 23 (1951), 191–193, Teorema 2 p.192, https://pure.tue.nl/ws/portalfiles/portal/4373475/597494.pdf (página conferida visualmente).
- A. Selberg, An Elementary Proof of the Prime-Number Theorem, Ann. Math. 50 (1949), 305–313, eq.(1.4) p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (página conferida visualmente).
- B. Green e T. Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), 1863–1935, Lema 4.1 p.1876, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf (página conferida visualmente, contexto da entrada interna 105–108; não atribuímos o lema de fase recíproca aos autores).

Limites: (1) é uma cota pontual real de uma parte absoluta de E_Q, incondicional, incluindo expoentes repetidos e qualquer módulo. (2) é dedução sem RH, mas usa os lemas analíticos internos 105–108, ainda sem revisão independente integral. A escolha de parâmetros melhora quantitativamente a fronteira, não atinge o setor de dois fatores grandes e cofatores longos em sua totalidade, nem resolve E_Q/H<2, R_Q, limiar efetivo ou Legendre. Não há reivindicação de originalidade científica ou certificação Lean. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
