# Etapa 144 — Separação da ordem da âncora e do quadrado primo coprimo

14/12/2026. HEAD inicial 03432518ae4cd5f488cb1b794737d3db81ae7c23 (143); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 141–143. Nesta etapa conservamos o quadrado de um único primo coprimo ao núcleo, isolado em 143, e restringimos a ordem relativa das menores âncoras. A entrada analítica é o crivo interno 122(4–5), na forma explicitada em 142–143; não houve auditoria independente daquela entrada.

## 1. Enunciado
Mesma notação de 143: H=2n+1, L=log n, W=30v²(1-v)² na janela aberta, t=r²b, b livre de quadrados, omega(b)>=4 par, r primo não dividindo b, (t,Q_z)=1. A(t)=sum_{d|t,d<sqrt(t)} lambda(d) log(t/d²). Denote por p<q os menores primos de b. Para 2<=z<=Y=n^.001, a massa absoluta normalizada M_< da classe p<r satisfaz

    M_< << 1/(z log² z) + n^(-1/2000).                         (1)

Para qualquer C>=1 fixo, a massa M_C da classe p<=z^C (sem restrição p<r) satisfaz

    M_C <<_C 1/(z log z) + n^(-1/2000).                       (2)

Assim, para z~D log n, a classe p<r pode ser removida com erro O_D(1/(L(log L)²)); e a classe p<=z^C com erro O_{C,D}(1/(L log L)). A massa total dos repetidos superiores tinha limite O_D(1/L) em 122/143. Com 143 e (1), resta estudar r<P^-(b), e com (2) pode-se também exigir P^-(b)>z^C, com o erro correspondente. Não se trata de uma nova cota para toda a classe conservada.

## 2. Contagem por tripla de primos
Como em 142, tau(x)=max(0,min(2 log p,log(pq)-|x|)). Para cada U1|b/(pq), V1=b/(pqU1), a decomposição exata é
    A(r²b)=sum_{U1} lambda(U1) sum_{j=0}^2 (-1)^j tau(log(U1/V1)+(2j-2)log r).
Prova: agrupe quatro divisores segundo os dois fatores p,q na meia soma de módulos; distribua os expoentes 0,1,2 de r. A igualdade lambda(r^j)=(-1)^j fixa o sinal intermediário. A coprimalidade de r e b é indispensável. Para majorar o módulo, descarte sinais somente depois desse agrupamento.

Para r,p,q<=Y, fixe j e camada 0<s<2 log p, e conte os pares U1,V1 com P^-(U1V1)>q, relaxando as demais condições na majorante positiva. A camada tau>s implica |log(U/V)|<log(pq)-s, onde U=r^j U1,V=r^(2-j)V1. Com D0=r²pq, a janela é n²<D0 U1V1<(n+1)². Os extremos da banda de U1 têm razão logarítmica log(pq)-s+log((n+1)/n), e U1_min>=n/(r^j pq)>=n/(r²pq), U1_max<=n+1. A integral sobre s do comprimento é 2 log p log q+2 log p log((n+1)/n). Aplicam-se precisamente as faixas de 142/143: para l1,l2<=q², j' = U1/l1 >> n^.994 e j'<=n+1; D0 U1_min>=n; D0 l1l2<=n^.008. O crivo de dimensão dois, com densidade local 2/h-1/h² para primos h<=q, dá principal H/(D0 log² q) vezes o comprimento e erro O(n^.75 q² n^o(1)) por camada. Assim, somando as três escolhas do expoente e usando sup W<=15/8, o principal normalizado por tripla é

    << log p/(r² p q log q).

Os restos, somados r,p,q<=Y e camadas de altura O(L), são O(n^.755+o(1)/H) (isto é, O(n^(-.245+o(1)))). Não se usa independência de eventos. A estimativa de contagem de 142/143 é uma dependência interna, não revalidada externamente nesta rodada.

## 3. Somar a ordem antes de descartar
Para (1), conserve p<r no principal. Removendo os cortes superiores e a condição r diferente de q apenas em majorante positiva, a série é

    S(z)=sum_{p>z} (log p)/p (sum_{q>p}1/(q log q)) (sum_{r>p}1/r²).

Por Chebyshev e soma parcial, os dois parênteses são O(1/log p) e O(1/(p log p)), respectivamente; logo S(z)<<sum_{p>z}1/(p² log p)<<1/(z log² z). Além disso S(z) tem essa ordem exata: para z grande restrinja p a (z,2z], r a (2z,4z], q a (4z,z²]. Pelo TNP e soma parcial, as três somas têm ordens 1, 1/(z log z), 1/log z. Portanto S(z)~ em ordem (asymp) 1/(z log² z). Isso demonstra otimalidade da SÉRIE majorante, não da massa M_<.

Para (2), o principal é majorado por (sum_{r>z}1/r²) sum_{z<p<=z^C}1/p <<_C 1/(z log z). Aqui a soma recíproca limitada segue por soma parcial de Chebyshev, integrando dt/(t log t) entre z e z^C. Não se exige que a ordem p<r seja satisfeita.

## 4. Âncoras grandes e cauda
Para r>Y até n^(2/3), conte H/r²+1 múltiplos, e para r>n^(2/3), fixe b<=O(n^(2/3)), com no máximo um r na janela (n/sqrt b,(n+1)/sqrt b). Multiplique por tau(t)log t=n^o(1), divida por H: O(n^(-1/2000)), como 142.

Para r<=Y, q>Y e p<=Y, b=pw com P^-(w)>Y. A cardinalidade de b é limitada por constante absoluta, e o agrupamento da seção 2 dá |A(t)|<<log p. Shiu (módulo 1) aplicado a g(w)=1_{P^-(w)>Y} na janela x=n²/(r²p), y=H/(r²p) dá << H/(r² p L): x>y>x^(1/4), log x comparável a L, g multiplicativa com parâmetros A=B=1, sum_{Y<h<=x}1/h=O(1). Relaxe somente condições positivas. Para (1) p<r<=Y; a massa é

    << L^-1 sum_{p>z} log p/p sum_{r>p}1/r²
    << 1/(L z log z),

dominada por (1), pois log z<=L. Para (2) a soma de log p/p até z^C é O_C(log z), logo o custo é O_C(1/(L z)), também dominado. Finalmente p>Y é impossível para (1) com r<=Y; para (2) conte b inteiro com P^-(b)>Y pelo mesmo Shiu, agora x=n²/r², y=H/r². Como cardinalidade limitada e |A(t)|<<L, o custo normalizado é O(sum_{r>z}1/r²)=O(1/(z log z)). Isso conclui as duas cotas. Nenhuma assíntota de primos em intervalos curtos é postulada.

## 5. Testes efetivamente executados
prime_square_anchor_order_test.js, corpo run executado duas vezes em V8, com resultados idênticos. Até 1500000: 21045 inteiros r²b elegíveis, 9227 com p<r, 11818 com p>r, 252684 termos de quartetos, 84692 não nulos; para TODOS os 21045 inteiros, exp(A) calculado por produto racional BigInt de divisores centrais igual ao produto de quartetos. 162 casos com p>r e A>0, logo a classe retida não admite sinal não positivo universal. A amostra não usa filtro primorial nem mede a massa assintótica.

Série S truncada em 1500000, calculada em ponto flutuante por somas de cauda: z=10,30,100,300,1000,3000; valores de S*z*log²(z) respectivamente 0.246296, 0.303496, 0.357520, 0.339388, 0.314600, 0.272623. A queda final pode refletir o truncamento, não contraria a ordem provada. T é a série auxiliar sum_{p>z}1/p sum_{r>p}1/r², também truncada. Testes não certificam a entrada de crivo nem as assíntotas. Código publicado primeiro em 43e468e6e42231b725f6a44b61d9635f59b4cc86, blob 4eef1e5047b631863d06eba4579872b458a26b8c; conteúdo recuperado e comparado integralmente.

Fontes primárias conferidas visualmente: Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305 eq.(1.1),(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; Nair–Tenenbaum, Short sums of certain arithmetic functions (1998), p.119, enunciado de Shiu e uniformidade, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf . Não atribuímos o crivo interno 122 a esses artigos.

## 6. Decisão e limites
Usar a ordem dos fatores para concentrar a massa que ainda importa, em vez de refinar novamente a correção quadrática. Nenhuma melhora de R_Q, da massa inteira E_Q, da classe p>r e p>z^C, nem E_Q/H<2. Incondicional quanto a RH, com dependência da estimativa interna 122/142–143, sem revisão externa ou Lean. Legendre e RH permanecem abertas. Não se reivindica prioridade científica. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
