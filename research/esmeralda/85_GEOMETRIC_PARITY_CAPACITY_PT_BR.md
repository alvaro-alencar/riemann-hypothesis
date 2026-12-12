# Etapa 85 — Cauda geométrica de paridade e capacidade negativa junto à fronteira

12/12/2026. HEAD inicial b69b2731fcb237ada619d647bbfac14f202a6c06. Lidas integralmente as etapas 81, 83 e 84 no HEAD. Melhoramos a multiplicidade da etapa 84 pelo teorema de Erdős–Ko–Rado (EKR) e preservamos a restrição multiplicativa dos divisores no termo principal. Isso produz uma cota pontual que tende a zero na fronteira de rugosidade de cada setor, ao contrário do majorante anterior. Independente de RH e dos lemas 65/77, mas reutiliza a cota elementar de A e o crivo da etapa 84.

## 1. Multiplicidade melhorada

Conserve X=n², H=2n+1, B=(n+1)², W e A da etapa 84. Para t livre de quadrados com 2m primos (m>=2), p=P^-(t), considere os divisores d=p prod U com |U|=m-2 entre os 2m-1 primos restantes. Seja F a família dos U ruins, isto é, d p>sqrt(t).

Para U,V disjuntos, restam três primos e d_U d_V<=t/p² (etapa 84, desigualdade exata). Portanto dois U,V ruins não podem ser disjuntos. Para m>=3, EKR aplica-se a uma família intersectante uniforme com N=2m-1, k=m-2, N>=2k. Assim

    #F <= binom(2m-2,m-3),
    #bons >= binom(2m-2,m-2).

Para m=2, U vazio e p²<sqrt(t) (os quatro primos são distintos); há exatamente um bom divisor. A mesma fórmula para #bons vale nesse caso. Referência primária: Erdős, Ko e Rado, Intersection theorems for systems of finite sets, QJM 12 (1961), 313–320, Teorema 1, p.313, DOI 10.1093/qmath/12.1.313; https://www.renyi.hu/~p_erdos/1961-07.pdf, primeira página conferida visualmente nesta rodada.

Pela cota combinatória de A demonstrada na etapa 84,

    |A(t)| <= 2 binom(2m-2,m-1) log p
            <= [2m/(m-1)] log p * #bons.

O fator 2m/(m-1) substitui 4r_m da etapa 84, inclusive m=2, em que passa de 8 para 4. Não afirmamos que EKR seja ótimo para a família física sujeita a A(t)!=0.

## 2. Cota uniforme preservando a geometria

Para m>=2 defina S_m(n,z)=sum 1/d sobre d livres de quadrados com omega(d)=m-1, p=P^-(d)>z, dp<=n+1. Para qualquer alpha fixo em (0,1/2), n>=2, z>=2 e M>=2,

    T_M(n,z)/H <= [1/alpha+O_alpha(1/log z)]
                      sum_{m>=M} [2m/(m-1)] S_m(n,z)
                    + O_alpha(z^(2alpha-1) log(2z)).                 (1)

As somas são finitas. O mesmo vale com qualquer filtro (t,Q)=1. Prova: conte cada t pelos bons divisores, relaxe o cofator apenas na soma positiva, use P^-(t/d)>p e o crivo de Selberg adaptado da etapa 84, com D=floor(p^alpha). A soma ponderada dos cofatores é <= H/[d G(D)]+O(p^(2alpha)), G(D)=log D+O(1). O fator 2m/(m-1)<=4 é uniforme, então o erro agregado é majorado pela mesma soma diádica da etapa 84: para P<=p<2P, d<=(n+1)/P, custo O((n+1)P^(2alpha-1)log(2P)). Cada d determina m unicamente. Não há erro multiplicado pelo número de setores. A restrição dp<=n+1 é preservada também no termo principal, não somente no erro.

Em particular, p^m<=n+1 e todo outro primo q|d satisfaz q p^(m-1)<=n+1. São condições necessárias, não suficientes. Daí

    S_m(n,z) <= sum_{z<p<=(n+1)^(1/m)} (1/p)
                    * [sum_{p<q<=(n+1)/p^(m-1)} 1/q]^(m-2)/(m-2)!.

Para m=2 a potência zero vale 1, inclusive quando a soma interior é vazia. Para m>=3, a restrição dp<=n+1 dá ainda o simplex multiplicativo abaixo.

## 3. Limite superior geométrico para expoente fixo

Fixe c>0, z=n^c. Para m>=2 ponha J_m(c)=0 se c>=1/m. Caso contrário, defina

    J_m(c) = 1/(m-2)! * integral over
              c<=u0<=1/m, ui>=u0 (i=1,...,m-2),
              2u0+sum_i ui<=1
              of du0/u0 * product_i dui/ui.

Para m=2, J_2(c)=log(1/(2c)) se c<1/2. A medida de primos sum_p (1/p) delta_{log p/log n} em [c,1+o(1)] converge fracamente à medida du/u por Mertens (diferenças em cada intervalo fixo, a medida limite é atomless). Para m fixo, os produtos dessas medidas convergem fracamente. As fronteiras das desigualdades lineares, incluindo igualdade entre coordenadas, têm medida zero. A diagonal de primos repetidos também tem massa O_c,m(sum_{p>n^c}1/p²)=o(1). Ordenar os m-2 primos diferentes custa precisamente (m-2)!; p já é identificado como o menor. A diferença log(n+1)/log n=1+o(1) no limite do simplex é absorvida por sanduíche com poliedros de fronteira deslocada. Logo S_m(n,n^c)->J_m(c), inclusive c=1/m. Para m>1/c+1 o suporte é vazio para n grande. Primeiro n->infinito para alpha fixo; depois alpha sobe a 1/2. De (1),

    limsup sup_Q T_M(n,n^c;Q)/H
        <= sum_{m>=M} [4m/(m-1)] J_m(c).                           (2)

T_M(...;Q) denota a cauda filtrada, não negativa. A mesma demonstração vale para um setor m individual. Por relaxar o simplex para uma caixa,

    J_m(c) <= 1/(m-2)! * integral_c^(1/m)
                 [log((1-(m-1)u)/u)]^(m-2) du/u.

Para c subindo a 1/m, o integrando tem ordem (1/m-u)^(m-2); portanto J_m(c)=O_m((1/m-c)^(m-1)). A cota da etapa 84 descartava a geometria e dava 8r_m log(1/c)^(m-1)/(m-1)!, que não tende a zero nessa fronteira. (2) não deve ser aplicada a c variável sem novo argumento; (1) sim. Mertens, Ein Beitrag zur analytischen Zahlentheorie, J. reine angew. Math. 78 (1874), 46–62, DOI 10.1515/crll.1874.78.46, é a mesma entrada clássica da etapa 84, não reconferida integralmente nesta rodada.

## 4. Capacidade negativa física de quatro fatores

Se 1/3<=c<1/2, somente o setor m=2 contribui assintoticamente à cauda m>=2 (o caso c=1/3 permite m=3, mas J_3=0). Para t=pqrs, a<=b<=e<=f os respectivos logs, a identidade exata é

    A(t)=-2 min(2a, max(0,a+b+e-f)).

Se f>=a+b+e, o agrupamento dos divisores dos três menores cancela a função linear, logo A=0. Caso contrário todos os divisores unitários estão abaixo de sqrt(t); os pares complementares contribuem os módulos dos três desequilíbrios. Assim A=-(a+b+e+f)+(e+f-a-b)+(b+f-a-e)+|a+f-b-e|, que dá a fórmula. O sinal é sempre não positivo. Logo, para a massa negativa N_4 dos quatro fatores rugosos, (2) dá

    limsup sup_Q N_4(n,n^c;Q)/H <= 8 log(1/(2c)).

Em c=9/20 isso é 8 log(10/9)<0.843; a etapa 84 dava 16 log(20/9)>12.7 para essa parcela. A desigualdade numérica segue por série alternada de log(1+1/9), truncada após cinco termos (8*(1/9-1/(2*81)+1/(3*729)-1/(4*6561)+1/(5*59049))<0.843). Isso é uma cota de capacidade de compensação negativa, não uma cota inferior para semiprimos, nem uma prova da desigualdade global E_Q/H<2. A rugosidade da etapa 79/80 ainda está longe da faixa c>=1/3. Não pressupomos que seja possível elevar aquele corte até aqui.

## 5. Testes e alcance

Executado o corpo run de geometric_parity_tail_test.js em V8 nesta rodada, antes de publicar o código 82bfce6c4261d2a4df2750802bb6a84187e05e09. Saída exata:
{"synthetic":210,"badPairs":3562483,"coefficientChecks":210,"physicalWindows":42,"physicalIntegers":41160,"physicalWitnesses":3983,"geometryChecks":3983,"aggregateChecks":42}.

Os 210 vetores de logs inteiros (4 a 16 fatores) verificam a interseção dos subconjuntos ruins, multiplicidade e a desigualdade do coeficiente; incluem teste da fórmula do setor quatro. Nas 42 janelas n=80,100,...,900, os divisores e as comparações de produtos são exatos em BigInt, com fatoração por menor primo; a soma de A e as desigualdades agregadas com logs reais usam ponto flutuante e tolerância explícita. Não se testou o limite de medidas nem as assíntotas, e não houve execução Node separada ou certificação Lean. A prova usa EKR e reutiliza a etapa 84, sem nova hipótese de distribuição pontual de primos. Sem revisão independente ou reivindicação de prioridade científica.

Decisão metodológica: restringir a capacidade negativa com geometria multiplicativa física, em vez de outra redução assinada de rugosidade ou uma mera reformulação. Ganho quantitativo junto à fronteira de cada setor; não resolve os semiprimos, a baixa rugosidade nem os quadrados próprios. Legendre e RH permanecem abertas. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
