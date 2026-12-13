# Etapa 108 — Âncoras do núcleo quadrado-livre e inclusão de fatores repetidos

13/12/2026. HEAD inicial a375a3189e134986af98d13e449aa502403259b2 (107); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 99, 105, 106 e 107. A extensão analítica reutiliza o lema recíproco e o crivo graduado de 105–107, com expoentes conferidos abaixo; não constitui validação independente de todos os ingredientes. Não pressupõe RH. A identidade algébrica da seção 2 é independente deles.

## 1. Resultado e recorte

Escreva t=a² b, b livre de quadrados (a não necessariamente coprimo a b). Para t não quadrado com lambda(t)=+1, b possui um número par positivo de primos; sejam p<q os DOIS MENORES primos de b, ou seja, de expoente ímpar em t. Fixe Q=1 ou um primorial fixo. H=2n+1, N<=n<2N, W_n(t)=30((t-n²)/H)²(1-(t-n²)/H)². Defina E_{p,q;Q}(n) como a contribuição real de E_Q da etapa 35 dos t com essas âncoras, sem restrição de liberdade de quadrados de t.

Existem constantes absolutas c0,C,b0>0 tais que para todo 0<c<=c0 fixo,

    limsup_{N->infty} sup_{N<=n<2N}
        sum_{p<q<=N^c} |E_{p,q;Q}(n)|/H <= C exp(-b0/c).     (1)

Consequentemente para qualquer Z=N^o(1), a soma dos módulos por âncora até Z é o(H), uniformemente em n. Este amplia 107 para TODOS os expoentes de fatores primos, mas agora seleciona as duas menores âncoras de expoente ÍMPAR, não necessariamente as duas menores que dividem t. Não é estimativa para o resíduo integral E_Q.

## 2. Projetor exato e correção detectada pelo teste

Para t não quadrado, lambda(t)=+1, o pareamento dos divisores da etapa 35 dá

    A(t) = (1/2) sum_{D|t} lambda(D) |log(t/D²)|.

Se p,q têm expoentes ímpares, particione os divisores em grupos de quatro U,pU,qU,pqU, onde U V=t/(pq), e as valorações de U em p e q são pares. As de V também são pares. A partição é única, por arredondamento de cada um dos dois expoentes do divisor para baixo até o par mais próximo. Com d=pq, x=log(U/V), a diferença alternada dos quatro valores absolutos dividida por 2 é

    tau(x)=max(0,min(2 log p,log d-|x|)).

Portanto A(t)=sum lambda(U) tau(x). Para lambda(t)=-1 e pelo menos duas âncoras ímpares, a mesma soma é zero por troca U,V. Logo a soma sobre AMBAS as paridades com lambda(V) reproduz exatamente a parcela par. Inteiros com somente uma âncora ímpar são de paridade ímpar e não são necessários.

Escreva U=u² U0, V=v² V0, U0,V0 livres de quadrados. Tome g=gcd(U0,V0), U1=U0/g, V1=V0/g. Então

    U=g u² U1, V=g v² V1, a=g u v, b=d U1 V1,
    lambda(V)=lambda(g)lambda(V1).

A inversa é válida exatamente com g livre de quadrados, gcd(g,b)=1, U1V1 livre de quadrados e P^-(U1V1)>q (1 é permitido). u,v são arbitrários positivos. Em particular g NÃO precisa ser coprimo de u,v. A condição gcd(g,b)=1 é essencial: a primeira execução do teste falhou em t=750=2*3*5³ porque permitir g=5 junto com U1V1=5 introduz representação indevida. Corrigida a inversa e incluída a condição de coprimalidade no crivo analítico. A igualdade de somas é exata por bijeção, não um modelo probabilístico.

## 3. Descarte de grandes quadrados e contagem recíproca deslocada

Fixe delta0=10^(-5), D0=floor N^delta0. Descarte a>D0. Para cada t o módulo do peso total é <=N^o(1) (cota de divisores e logs). A contagem de representações (a,t) com a²|t, a>D0, é O(N/D0+N^(2/3)): até Y=floor N^(2/3) some H/a²+1; acima, escreva t=a²m e conte m=O(N^(2/3)), com no máximo um a por m. Logo a cauda, inclusive soma de módulos por âncora, é o(H).

Para a<=D0 fixe g,u,v,p,q, com a=g u v, g livre de quadrados, gcd(g,pq)=1; se Q primorial, exija p,q maiores que seus primos e gcd(a,Q)=1. O filtro em U1V1 implica automaticamente a coprimalidade restante com Q. Ponha D_eff=d a². A camada tau>s, 0<=s<2log p, equivale à banda

    sqrt(t) exp(s/2)/(d g v²) < V1 < sqrt(t) exp(-s/2)/(g v²).

Congele sqrt(t) em n, definindo L_-,L_+ pelos extremos acima. As fronteiras movem-se por <=1 e cada V1 afetado tem O(1) parceiros U1, pois D_eff V1>= n-O(D_eff) na região. O comprimento logarítmico da banda é log d-s, como na 106. Para divisibilidades l1|U1,l2|V1 e intervalo de produto (A,B] de largura h na janela, o principal assinado antes dos filtros é

    lambda(l2) h/(D_eff l1 l2) sum_{L_-/l2 < x < L_+/l2} lambda(x)/x,

e o principal sem sinal é h(log d-s)/(D_eff l1 l2); restos O(N^(0.99+o(1))). O fator externo lambda(g) é inofensivo. Justificamos a faixa de expoentes em vez de aplicar literalmente a hipótese de 105.

Escolha eta=delta=10^(-4), D=floor N^delta, c0<=eta/8 e menor se necessário como na 107. A expansão abaixo exige l_i<=D² N^eta g<=N^0.00031; D_eff<=N^(2c0+2delta0)<=N^0.000045. Em blocos diádicos x~X da banda congelada temos X>=N^0.9995 e X<=O(N/l2) para N suficientemente grande. O parâmetro de fase F0=j T/(D_eff l1 l2 X) fica entre N^0.999 e N^1.011 (1<=j<=N^0.01, T na janela): a cota superior usa X >= const*n/(d g v² l2), de modo que D_eff l2 X >= const*n*g*u². Após retirar o quadrado da convolução de Liouville com índice <=N^0.01, Y=X/índice²>=N^0.979. São exatamente as folgas da seção 2 da etapa 106: tipo I interno >=N^0.779-o(1), tipo II maior índice >=N^0.4895-o(1), menor >=N^0.1/2. A desigualdade de diferenças com R=N^0.1 dá os expoentes -0.17875 e -0.0495, e duas raízes preservam economia >0.01. O lema de fase e a discrepância de pisos de 106 aplicam-se portanto com o mesmo erro; o TNP clássico de Möbius e a convolução de Liouville dão a mesma economia harmônica logarítmica arbitrária, pois todos os argumentos são >=N^0.9995. Os extremos inteiros de t custam no máximo N^o(1). Não se usa TNP em intervalos curtos.

## 4. Crivo conjunto e soma dos erros

Além da rugosidade I da etapa 107, imponha exatamente J=1_{gcd(g,U1V1)=1}. Só os primos de g maiores que q precisam entrar em J, pois os outros já estão no filtro I; use essa versão de J também fora de I. Na expansão quadrática trunque em f<=D, f livre de quadrados, P^-(f)>q, gcd(f,g)=1. Onde I J=1, a expansão de mu²(U1V1) por f²|U1V1 é exata antes do truncamento. A cauda f>D custa o(H) por contagem de quadrados como na seção 3: f²|t, e todas as representações auxiliares por t são <=tau_div(t)^O(1) (cada variável inteira positiva divide t, número fixo de variáveis). Isso vale mesmo antes de impor liberdade de quadrados de U1V1.

Substitua I por A da etapa 107, mantendo J exato. O erro em módulo é majorado por B J sum_{f<=D,...}1_{f²|U1V1}, com B>=A-I>=0 da mesma etapa. Os três conjuntos de primos usados nas expansões (<=q, divisores de g maiores que q, e divisores de f) são disjuntos. Para J, inclusão-exclusão exata sobre os divisores do produto dos primos de g maiores que q, usando a identidade de três parcelas para 1_{r|U1V1}. Para o crivo quadrático, cinco parcelas da 106. Isso justifica l_i<=D² N^eta g.

O número de termos de J é <=4^omega(g)=N^o(1). O número de triplas g,u,v com a<=D0 é <=D0^(1+o(1)) (para a fixo, <=tau_3(a)). Ao somar todos os restos recíprocos sobre p,q, triplas e termos de crivo, o custo é

    N^(0.99+2c0+delta0+delta+eta+o(1))=o(H),

inclusive os fatores logarítmicos das camadas. No principal assinado, a soma de coeficientes absolutos com peso 1/(l1l2) da expansão de J é <=prod_{r|g}(1+2/r+1/r²)<<log²(2N); a de A é <<log²(2q), e a quadrática é O(1). O TNP com economia logarítmica arbitrária absorve todos os logs. A soma dos pesos 1/a² sobre as triplas é finita:

    sum_{g livre de quadrados,u,v>=1} (g u v)^(-2) <= zeta(2)^3.

No erro POSITIVO do crivo, conserve os sinais internos de J: sua densidade é prod_{r|g,r>q}(1-1/r)^2<=1. A densidade quadrática somada é O(1); a densidade de B é <<V(q) exp(-b0 log N/log q), com V(q)=prod_{r<=q}(1-1/r)^2 da 107. Assim o erro principal por tripla, camada e par é

    << h (log d-s)/(d a²) V(q) exp(-b0 log N/log q).

A independência aqui é somente da álgebra multiplicativa de principais, por disjunção dos primos, não hipótese estatística. Integre s (integral de log d-s até 2log p =2log p log q), integre superníveis do kernel (altura 15/8, intervalos) e some as triplas pelo produto convergente acima. A soma restante por p,q é exatamente a da seção 5 da 107:

    << sum_{q<=N^c} (1/q) exp(-b0 log N/log q) + o(1)
    << exp(-b0/c)+o(1).

A desigualdade é para soma dos módulos por âncora (antes da aplicação da desigualdade triangular entre triplas, somamos as triplas para que a projeção de paridade seja exata). As caudas quadráticas foram controladas em módulo. Isto dá (1). O caso subpolinomial segue por monotonicidade do corte na soma de módulos e c->0. Nenhuma conclusão de cancelamento o(H) para c fixo.

## 5. Testes, fontes, saldo

Código odd_kernel_square_split_test.js: corpo run executado efetivamente em V8. A primeira versão falhou em t=750 e motivou o filtro gcd(g,b)=1. A versão corrigida foi executada duas vezes; a segunda execução é a versão publicada, código blob fc0af7673cf7f944ff189313d83b472b0ef774ef. Saída:

    {"limit":100000,"eligible":81056,"even":49540,"odd":31516,"repeated":29855,"repeatedNonzero":18750,"witnesses":260732,"reconstructed":260732,"layerChecks":1042928,"excludedOverlap":14435}

Verifica a partição dos divisores, igualdade racional exata de exp(A) e do produto de exp(tau) com sinais (BigInt), anulação dos ímpares, bijeção das triplas e camadas s=log k com limites estritos comparados em inteiros. Os 18.750 casos repetidos não nulos são de paridade par. Os testes são finitos, não estimam o regime assintótico nem verificam o lema recíproco.

Fontes primárias reconferidas visualmente: Green–Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), pp. 1864 e 1877, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf (TNP de Möbius e identidade de Vaughan); Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf (discrepância). Os outros ingredientes analíticos são herdados das etapas 105–107. Não se reivindica prioridade científica.

Ganho: o setor não livre de quadrados não precisa mais ser deixado inteiramente de fora; controlamos a contribuição REAL de E_Q quando a segunda menor âncora de expoente ímpar está no corte admissível. Os quadrados próprios R_Q da etapa 35 são uma soma DIFERENTE e sua cota não foi melhorada. Faltam as âncoras grandes, incluindo semiprimos com q grande; o contraste de dois sinais C_w não foi estimado. Sem limiar efetivo, revisão independente ou certificação Lean. Não se obtém E_Q/H<2, Legendre ou RH. Apenas branch de pesquisa; sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
