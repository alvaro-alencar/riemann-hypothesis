# Etapa 148 — Bloco polilogarítmico de âncoras múltiplas separado da cauda

14/12/2026 (Brasília). HEAD inicial 369e7a3e0c16d45c3b494cb3ccf2c5b4df4d311a (147), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidos HEAD/147, 145 e 146. A 147 trata exatamente duas âncoras até Z e terceira >Y. Aqui permitimos quantidade arbitrária de âncoras até Z, incluindo terceira e quarta pequenas, desde que não haja fatores intermediários entre Z e Y. Não se reivindica prioridade bibliográfica.

## 1. Enunciado

Use H=2n+1, N=n+1, W(t)=30v²(1-v)², v=(t-n²)/H, A(t)=sum_{h|t,h²<t} lambda(h) log(t/h²). Fixe K>=1, delta>0, z~delta log n, Z=(log n)^K, Y=n^(1/100), Q_z=prod_{p<=z}p. Se Z<=z, a classe é vazia. Seja J_multi a soma W(t)|A(t)| na janela aberta, sobre t livre de quadrados de cardinalidade par >=4, coprimo a Q_z, com pelo menos dois fatores <=Z e nenhum fator em (Z,Y]. Podem ser mantidos filtros adicionais arbitrários no majorante.

Então, para todo n suficientemente grande, pontualmente,

    J_multi/H <<_{K,delta} (loglog n/log n)^2.

Não se fixa a cardinalidade da parte pequena nem do núcleo inteiro. O ganho em relação a 147 é a extensão da economia quadrática à união de todas as cardinalidades pequenas, em particular às classes com terceiro fator <=Z, sem usar os lemas assinados 105–108. Não se afirma uma economia para todos os casos de terceira âncora pequena: a lacuna (Z,Y] é necessária a esta prova.

## 2. Identidade de deslocamento e banda

Seja d o produto de TODOS os primos <=Z de t. Escreva d=pq m, p<q seus dois menores fatores. Pela complementação em paridade par e pelo agrupamento das duas âncoras da 147,

    A(t)=sum_{c|m} sum_{UV=t/d} lambda(c)lambda(U)
           tau(log(c² U/(m V))),
    tau(x)=max(0,min(2log p,log(pq)-|x|)).

De fato cada divisor do núcleo restante t/(pq) se escreve unicamente cU, com c|m e U|t/d, e seu complementar é (m/c)V. A segunda diferença de |x|/2 é tau; os quatro divisores têm sinais alternados. Não se exige que m tenha cardinalidade par; o sinal vem de lambda(cU). Só depois tomamos módulo.

Na camada 0<=s<2log p, tau(log(c²U/(mV)))>s equivale a

    sqrt(t)e^(s/2)/(pq c) < U < sqrt(t)e^(-s/2)/c.

Em toda a janela usamos a banda externa R_s=n e^(s/2)/(pq c), B_s=N e^(-s/2)/c. A largura log(B_s/R_s)=log(pq)-s+log(N/n) independe de c e m. Sua integral em s é 2log p log q+2log p log(N/n). Além disso, R_s>=n/d, B_s<=N. Os dois blocos U,V são Y-rugosos, inclusive quando um é 1, por definição de d e pela lacuna. Essa propriedade não vale para um subconjunto arbitrário das âncoras pequenas.

## 3. Discrepância e dois crivos

Primeiro restrinja d<=n^a, a=1/50. Tome b=1/100, D=floor(Y), G(D)=sum_{r<=D}mu²(r)/phi(r)=log D+O(1) (derivação algébrica na 147, seção 4). Para qualquer subintervalo (A,B] da janela de comprimento h<=H e l1,l2<=D², conte U na banda externa, l1|U, l2|V, dUV em (A,B]. A fórmula de pisos da 147 permanece válida com este d. O principal é h log(B_s/R_s)/(d l1 l2); o erro harmônico O(h/(d l2 R_s)) é O(1). No bloco U~P, P>=R_s/2, P<=N, a fase kT/(d l1 l2 j), j=U/l1, T=A ou B, tem segunda derivada comparável em módulo a kT l1²/(d l2 P³). A desigualdade de segunda derivada (ou a trivial quando a derivada é grande) dá

    |sum e(f(j))| << sqrt(kT/(d l2 P)) + sqrt(d l2 P³/(kT l1²))
                    << sqrt(kn)+n^(1/2+a/2+b)/sqrt(k).

A primeira estimativa usa dP>=n/2; a segunda d<=n^a e l2<=n^(2b). Como 1/2+a/2+b=.52, Erdős–Turán com corte floor(n^(1/4)) e integração das partes fracionárias fornece erro O(n^(3/4)log(2n)), uniformemente em d,c,p,q,s,h,l1,l2. Blocos vazios são omitidos; para P/l1<1 vale a estimativa trivial de no máximo um ponto.

Use os dois pesos de Selberg F(U)F(V) da 147, seção 4: F>=0, F=1 em números Y-rugosos, coeficientes |xi_i|<=1, xi_1=1 e soma xi_i xi_j/[i,j]=1/G(D). Expandindo os quatro pesos e usando a discrepância acima, a contagem rugosa é majorada por

    h log(B_s/R_s)/(d G(D)^2) + O(D^4 n^(3/4)log(2n)).

Integre as camadas em s e os superníveis de W (intervalos, integral de comprimentos H, altura 15/8). Para cada d,c obtemos

    H*2(log p log q+log p log(N/n))/(d G(D)^2)
       + O(D^4 n^(3/4)log²(2n)).

A soma sobre d<=n^a e c|m tem no máximo n^(2a) termos, pois tau(d)<=d. Assim o resto normalizado é O(n^(-17/100)log²(2n)). Relaxamos filtros somente no majorante positivo.

## 4. Soma sobre cardinalidade arbitrária

Fixe p<q<=Z, p>z. Como m é livre de quadrados, primo a pq, com fatores em (q,Z], a soma dos pesos 2^omega(m)/m é no máximo

    prod_{z<r<=Z, r primo}(1+2/r) <<_{K,delta} 1.

Pelo TNP, pi(x)<<x/log x; soma parcial dá sum_{z<r<=Z}1/r << 1+log(log Z/log z)=O_{K,delta}(1), pois z~delta log n. A mesma entrada dá sum_{p<=Z}log p/p=O(log Z). Logo, mesmo removendo o corte d<=n^a do PRINCIPAL positivo, este é

    <<_K H (log Z)^2/G(D)^2.

O fator de Euler é essencial: não multiplicamos um erro uniforme por uma cardinalidade ilimitada. Se z fosse fixo, essa mesma estimativa perderia uma potência de log Z. Aqui G(D)~b log n e log Z=K loglog n.

## 5. Cauda d>n^a, sem crivo interno

A parte pequena d é livre de quadrados e Z-lisa. Se d>n^a, existe e|d com n^a/Z<e<=n^a: multiplique fatores sucessivos até cruzar n^a/Z. O primeiro cruzamento não supera n^a. Para cada e, a contagem de múltiplos na janela é <=H/e+1<=2H/e para n grande. Com sigma=1/(2K),

    sum_{e>n^a/Z, e sf, P^+(e)<=Z} 1/e
      <= (n^a/Z)^(-sigma) prod_{p<=Z}(1+p^(-1+sigma))
      = n^(-a sigma+o(1)).

De fato o log do produto é O_sigma(Z^sigma)=O_sigma(sqrt(log n)), por soma sobre todos os inteiros. O fator Z^sigma é subpolinomial. Esta estimativa não requer coprimalidade com Q_z. Uniformemente t~n², |A(t)|<=tau(t)log t=n^o(1), pela cota elementar de divisores (para cada epsilon>0, fatores primos suficientemente grandes satisfazem 2<=p^epsilon, e os finitíssimos menores custam uma constante na classe sf). W<=15/8. Portanto a cauda normalizada é O(n^(-a sigma+o(1))) e é desprezível frente à economia quadrática. Isso fecha a cota sem restringir cardinalidade ou produto pequeno. Não há hipótese sobre a distribuição de primos em intervalos curtos nem RH.

## 6. Testes, fontes e limitações

Código multiple_small_anchor_gap_test.js, commit 43b0d4bfdc333e26c4864ae949064c871eb08ac9, blob af0bbc21776f717ebd85fbff53569bef0266cec6. Corpo run executado duas vezes em V8, com saídas idênticas:
{"limit":300000,"cases":74655,"multi":49886,"maxAnchors":6,"terms":309060,"bands":927180,"tails":144341,"positive":795}
Para cada t sf par com >=4 fatores, compara exp(A) por enumeração direta e exp da identidade deslocada para todo corte k=2,...,omega(t), usando razões BigInt exatas, sem tolerância. Verifica a banda por comparações de quadrados para S=e^s em {1,p,p²}, inclusive fronteiras; testa a existência do divisor testemunha para três cortes inteiros. Os 795 positivos contam pares (t,k), não inteiros distintos. Os testes são algébricos e não certificam as assíntotas, a discrepância ou o crivo. Código recuperado após escrita e comparado exatamente.

Fontes visualizadas nesta rodada: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; N. Elkies, Exponential sums III, desigualdade II p.1, https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305, eq.(1.1), https://davidoffner.wordpress.com/wp-content/uploads/2016/06/selberg-elempnt1949.pdf . Atenção: nesta cópia a eq.(1.4) está impressa com denominador x, e não p; não a utilizamos, nem dependemos de correção editorial. As duas estimativas de soma de primos seguem por soma parcial do TNP (1.1). A adaptação da discrepância e o corte de Rankin acima são deduções deste caderno, não teoremas atribuídos a essas fontes.

Decisão: absorver todas as âncoras polilogarítmicas de uma vez e controlar produtos grandes pela testemunha divisora, em vez de repetir a prova para cada cardinalidade. Limite: exige ausência de fatores em (Z,Y]; a região sem lacuna, a massa global de E_Q e R_Q não melhoram. Sem revisão independente, certificação Lean, limiar explícito ou prova de Legendre/RH. Nenhum merge, force, PR upstream, build remoto solicitado ou gasto externo.
