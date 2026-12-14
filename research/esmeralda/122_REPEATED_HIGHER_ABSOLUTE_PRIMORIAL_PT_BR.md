# Etapa 122 — Descarte ABSOLUTO dos núcleos superiores repetidos sob primorial

13/12/2026. HEAD inicial 9a069558304e2d526990934f74b0f05e276749cd (121); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,84,86,88,89,91–92,96,108,111–112,119–121. A 96 crivou simultaneamente os setores superiores squarefree; a 108 incluiu repetidos, porém no controle assinado de duas âncoras pequenas; a 112(5) controla absolutamente apenas núcleos semiprimos repetidos. A 119 controla a diferença ASSINADA do setor superior sob primorial. Aqui combinamos a bijeção algébrica de 108 com a contagem NÃO ASSINADA de 96 para obter um descarte absoluto de todos os núcleos superiores repetidos, sem RH nem o lema de fase recíproca assinado 105–108. Não se reivindica prioridade científica.

## 1. Enunciado

X=n², H=2n+1, B=(n+1)², W(t)=30v²(1-v)², v=(t-X)/H no suporte, A(t)=sum_{d|t,d<=n} lambda(d) log(t/d²). Escreva unicamente t=a² b, b squarefree, não necessariamente coprimo a a. Para Q inteiro positivo arbitrário, defina

    J_Q(n)=sum_{X<t<B, a>=2, omega(b)>=4 par, (t,Q)=1} W(t)|A(t)|,
    T(Q)=sum_{a>=2,(a,Q)=1} d_3(a)/a²
        =prod_{p não divide Q}(1-p^-2)^(-3)-1.

d_3 conta triplas ordenadas de fatores de a. Demonstramos, com constante absoluta (os expoentes abaixo são fixos),

    J_Q(n)/H << [1+sum_{p<=n^(1/1000), p não divide Q}1/p] T(Q)
                    + O(n^(-1/2000)).                         (1)

Vale inclusive com a máscara escolhida adaptativamente, sem restrição no tamanho de Q, e com restrições adicionais nos inteiros (a soma é positiva). Para o maior primorial Q_*(n)<=n^D, D>0 fixo, com maior primo z~D log n,

    J_Q*/H <<_D 1/log n.                                     (2)

O mesmo vale para Q múltiplo de Q_* por positividade. Isso não é a cota da diferença assinada V_Q-V_Q^sf: majoramos a SOMA DOS MÓDULOS de todos os inteiros superiores repetidos. A contribuição negativa e a positiva separadamente também são pequenas. Pela 112(5), que usa uma entrada distinta de Granville–Ramaré e não foi integralmente reprovada nesta rodada, o setor repetido semiprimo tem orçamento O_D(H/(log n log log n)). Assim TODOS os termos repetidos de E_Q têm massa absoluta O_D(H/log n) sob primorial. O termo R_Q é outra soma, não melhorada aqui.

## 2. Cauda de quadrados e âncoras com segundo primo grande

Fixe b0=delta=1/1000, Y=n^b0. Para a>n^delta a cota trivial |A(t)|<=d(t) log t=n^o(1) basta: até a<=n^(2/3) conte H/a²+1 múltiplos de a²; acima disso fixe o cofator b<=O(n^(2/3)), com no máximo um a em (n/sqrt b,(n+1)/sqrt b). O número de representações é O(n^(1-delta)+n^(2/3)). Esta estimativa conta inclusive representações não canônicas, portanto é majorante legítima. A altura de W é limitada e o resto normalizado é O(n^(-delta+o(1)))=O(n^(-1/2000)).

Para a<=n^delta sejam p<q os dois menores primos do núcleo b. Se q>Y, todos exceto p excedem Y e omega(b)<=1+log B/log Y=O_b0(1). Agrupe os expoentes de cada primo de b em pares (2j,2j+1), e escolha isoladamente os expoentes dos demais primos. Existem <=d(a²) cubos. Agrupando as duas primeiras coordenadas em cada cubo, a diferença finita é o trapézio da seção 3, de altura 2log p; o número das coordenadas restantes é limitado por uma constante dependente de b0. Logo |A(t)|<<_b0 d(a²) log p, inclusive sobreposição de a e b. Como omega(b)>=4, p^4<=b<=B, então p<=sqrt(n+1). Escreva b=p v. Todos os fatores de v são >Y. Retire apenas em majorante positiva a liberdade de quadrados de v e as condições de coprimalidade em p,v (mantenha (a,Q)=1).

O crivo superior unidimensional de Selberg demonstrado em 84, com nível D_s=floor(Y), dá após integrar superníveis de W,

    sum_{v:P^-(v)>Y} W(a² p v)
         <= H/(a² p G(D_s))+O(Y²),
    G(D_s)=log D_s+O(1).

O termo principal somado com d(a²) log p custa O(H sum_{a>=2,(a,Q)=1}d(a²)/a²) pela forma de Mertens sum_{p<=x}log p/p=log x+O(1). O resto é O(n^(1/2+delta+2b0+o(1))) antes de normalizar: há <=sqrt(n+1) primos p, <=n^delta valores de a, e d(a²)log p=n^o(1). Como d(a²)<=d_3(a) localmente (2e+1<=(e+1)(e+2)/2), isso é compatível com (1).

## 3. Âncoras pequenas: bijeção com quadrados e trapézio

Agora p<q<=Y. Para lambda(t)=1, A(t)=(1/2)sum_{D|t}lambda(D)|log(t/D²)|. Agrupe quartetos U,pU,qU,pqU, com U de valoração par em p,q e V=t/(pqU). A diferença alternada dos quatro módulos dividida por 2 é

    tau(x)=max(0,min(2log p,log(pq)-|x|)), x=log(U/V).
    A(t)=sum_{quartetos}lambda(U) tau(x).

Escreva U=u²U0, V=v²V0, U0,V0 sf; g=gcd(U0,V0), U1=U0/g,V1=V0/g. Então a=g u v, U=g u² U1, V=g v² V1, b=pq U1 V1. Os primos de U1V1 são >q e o produto é sf. g é sf, coprimo a b (não necessariamente a u ou v). Esta é a bijeção da 108, conferida novamente; não usamos sua estimativa assinada. Após valor absoluto e soma por quartetos, relaxe as restrições de liberdade de quadrados, coprimalidade e paridade de U1,V1, somente em majorante positiva. Mantenha (a,Q)=1 e p,q não divisores de Q. Cada a admite no máximo d_3(a) triplas g,u,v. Não se multiplica por d(a²) adicionalmente: os quartetos restantes são exatamente os pares U1,V1.

Ponha d=pq, D0=d a². A camada tau>s, 0<=s<2log p, exige

    sqrt(t) exp(s/2)/(d g u²) < U1 < sqrt(t) exp(-s/2)/(g u²).

Aumente para a banda fixa (L_s,R_s], L_s=n exp(s/2)/(d g u²), R_s=(n+1)exp(-s/2)/(g u²). Nenhum erro de congelamento, pois é inclusão, não igualdade. L_s>=n/(d a²), R_s<=n+1 e

    integral_0^(2log p) log(R_s/L_s) ds
          =2log p log q+2log p log((n+1)/n).                 (3)

As desigualdades estritas originais não causam problema ao majorar pelo extremo direito fechado.

## 4. Discrepância uniforme NÃO ASSINADA na banda dilatada

Para intervalo J=(A0,B0] dentro da janela, comprimento h<=H, e l1,l2<=q², a contagem de pares com l1|U1,l2|V1, U1 na banda e D0 U1 V1 em J é exatamente a soma em L_s/l1<j<=R_s/l1 de

    floor(B0/(D0 l1 l2 j))-floor(A0/(D0 l1 l2 j)).

A parte sem pisos é h log(R_s/L_s)/(D0 l1 l2)+O(1): erro harmônico O(h/(D0 l2 L_s))=O(1), pois D0 L_s>= n*g*v². Para o erro dos pisos, em cada segmento diádico j~P da banda, P>>n^(1-4b0-2delta)=n^.994 e P<<n. A fase f(j)=k T/(D0 l1 l2 j), T=A0 ou B0, tem segunda derivada positiva comparável em cada segmento, com

    c k n^(-1.008) <= f''(j) <= C k n^(-.982).

De fato D0<=n^.004, l1l2<=n^.004 e j<=n+1 dão a primeira desigualdade; j>>n^.994 e denominador D0 l1 l2>=1 dão a segunda. Van der Corput II dá O(n^.509 sqrt(k)+n^.504/sqrt(k)) por segmento. Erdős–Turán com K=floor(n^1/4) dá discrepância absoluta O(n^.75) por segmento: os termos são O(n/K), O(n^.509 sqrt K) e O(n^.504); os dois últimos são menores. A integração da discrepância sobre a variável fracionária dá o erro das somas de partes fracionárias relativamente a metade do número de termos. As duas metades cancelam na diferença de pisos. Logo a contagem é

    h log(R_s/L_s)/(D0 l1 l2)+O(n^.75 log(2n)),             (4)

uniformemente em a<=n^delta, q<=Y, s, J, g,u,v,l1,l2. Não se introduz lambda(j) nessa estimativa. Em particular não usamos a parte difícil da 105–108.

## 5. Crivo de dimensão dois e preservação da densidade de a

Para e sf, a expansão de 1_{e|U1V1} usa por primo a identidade 1_{r|U1}+1_{r|V1}-1_{r|U1,V1}. Com (4), obtém densidade g2(e)=prod_{r|e}(2/r-1/r²), erro O(3^omega(e)n^.75 log(2n)). Use pesos quadráticos de Selberg xi_i com i<=q, xi_1=1, |xi_i|<=1, e suporte sf, como na 96. O quadrado vale 1 se P^-(U1V1)>q. Para explicitar a entrada: com h2(r)=g2(r)/(1-g2(r)) em primos e extensão sf multiplicativa, a forma se diagonaliza por y_e=sum_{e|i}xi_i g2(i) em sum_e y_e²/h2(e). Escolha y_e=mu(e)h2(e)/G2(q) e inverta por Möbius, G2(q)=sum_{e<=q}h2(e). O mínimo é 1/G2(q) e xi_1=1. A cota dos pesos segue da fórmula

    |xi_i|=prod_{r|i}(1-g2(r))^-1 *
            sum_{k<=q/i,(k,i)=1} h2(k)/G2(q) <=1,

pois G2 contém os termos kf para f|i, cuja soma local é prod_{r|i}(1+h2(r)). A expansão do quadrado usa e=[i,j]<=q² e, na inclusão-exclusão, l1,l2<=q². A soma de erros é O(n^.75 q² n^o(1)), usando 3^omega(e)=n^o(1).

A assíntota G2(q)=(1/2)log² q+O(log(2q)) segue da convolução com d_2(j)/j: fatores locais auxiliares (1+h2(r)r^-s)(1-r^(-1-s))² valem 1 em s=0 e seus coeficientes não constantes são O(r^-2), somáveis mesmo com peso (1+log j)^2. Por soma harmônica sum_{j<=x}d_2(j)/j=(1/2)log² x+O(log(2x)); convolução dá a fórmula acima. Em particular G2(q)>>log² q. Reproduzimos o argumento de 96, não invocamos uma assíntota de pares primos.

Integre os superníveis intervalares de W, com comprimento médio H, e as camadas (3). Para cada tripla e par p,q o resultado é

    sum_{U1,V1:P^-(U1V1)>q} W(D0 U1V1) tau(log(u²U1/(v²V1)))
      <= H[2log p log q+2log p log((n+1)/n)]/(a² p q G2(q))
          + O(n^.75 q² n^o(1)).

A integração da altura 2log p entra em n^o(1). O erro agregado sobre p,q<=Y e g,u,v com a<=n^delta é O(n^(.75+4b0+delta+o(1)))=O(n^(.755+o(1))), pois o número de triplas é <=sum_{a<=n^delta}d_3(a)=n^(delta+o(1)). O termo principal retém a densidade 1/a² em todas as camadas. Por TNP de Selberg e soma parcial (ou Chebyshev), sum_{q>p}1/(q log q)<<1/log p. Portanto o principal total é

    << H sum_{a>=2,(a,Q)=1} d_3(a)/a² *
                           sum_{p<=Y,p não divide Q}1/p.

Somando com a seção 2, obtemos (1), sem hipótese de RH. A prova da forma de Mertens utilizada na seção 2 pode ser feita sem confiar na gralha da eq.(1.4) do fac-símile de Selberg: use log(floor(x)!)=sum_{p^k<=x}log p floor(x/p^k), substitua pisos por x/p^k com erro O(x) via Chebyshev, use Stirling e convergência do termo k>=2.

## 6. Consequência para o primorial e limites

Para Q_* com maior primo z, o TNP dá z~D log n e sum_{r>z}r^-2~1/(z log z), por soma parcial. Logo T(Q_*)~3/(z log z) pelo logaritmo do produto de Euler. A soma em p de (1) é O(log log n), portanto (2) segue. A novidade é um descarte ABSOLUTO de toda a região superior repetida, inclusive quando as primeiras âncoras são grandes. Comparar com a 119(2) somente assinada: não se pode inferir (2) daquela identidade por desigualdade triangular. Não reivindicamos melhora do erro assinado de 119 (que pode ser menor), nem uma cota o(H) para os repetidos quando Q=1. A consequência para o E_Q inteiro usa adicionalmente 112(5), cuja série de d(a²) é <=T(Q). O controle de R_Q da 82/116 continua separado.

## 7. Testes e fontes

O corpo run de repeated_higher_absolute_test.js foi executado duas vezes em V8; nesta segunda execução antes de escrever os arquivos. Crivo SPF até 360000; 550 janelas n=50,...,599, 12161 inteiros repetidos de núcleo par superior, 8398 com sobreposição de a e b. Verificação do coeficiente assinado por exp(A) em razões BigInt exatas, com corte de divisores físico. Para camadas s=log k, k=1,p,p², comparamos produtos inteiros, não logs flutuantes; testamos a inclusão na banda e a anulação na fronteira. Também contamos triplas, densidades locais e pisos por enumeração direta. Não se simulou a escala n^.001 de maneira assintótica, nem se verificaram numericamente as cotas de discrepância ou os restos assintóticos. Saída efetiva:
{
  "cases": 12161,
  "repeated": 12161,
  "overlap": 8398,
  "physicalWindows": 550,
  "divisorTerms": 263568,
  "groups": 131784,
  "layers": 395352,
  "relaxedChecks": 64120,
  "highCutChecks": 25248,
  "triples": 599,
  "floorChecks": 324,
  "densityChecks": 8,
  "rows": [
    {
      "n": 100,
      "terms": 2,
      "groups": 16
    },
    {
      "n": 200,
      "terms": 11,
      "groups": 108
    },
    {
      "n": 300,
      "terms": 17,
      "groups": 188
    },
    {
      "n": 400,
      "terms": 28,
      "groups": 312
    },
    {
      "n": 500,
      "terms": 48,
      "groups": 516
    },
    {
      "n": 599,
      "terms": 43,
      "groups": 464
    }
  ]
}

Fontes consultadas nesta rodada e páginas visualizadas: P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305 eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; N. Elkies, Exponential sums III: the van der Corput inequalities, notas de curso Math 229, desigualdade II, p.1, https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf (fonte expositiva, não artigo original de van der Corput). As formas de crivo usadas são deduzidas em 84,96 e acima. Não atribuímos o novo resultado a essas fontes.

Decisão: usar a informação absoluta para que a remoção de repetidos seja segura mesmo em futuras decomposições por sinal ou subconjunto. Resta o núcleo squarefree, especialmente os setores de seis ou mais fatores na faixa rugosa da 120–121. Nenhuma nova cota pontual decisiva para E_Q/H<2, nenhuma melhora de R_Q, nenhum limiar efetivo para Legendre, revisão independente ou certificação Lean. Não se afirma prova de Legendre ou RH. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
