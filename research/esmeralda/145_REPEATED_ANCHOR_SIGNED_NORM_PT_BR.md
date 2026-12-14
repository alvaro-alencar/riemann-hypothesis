# Etapa 145 — Norma assinada por núcleo quadrático e duas âncoras

14/12/2026. HEAD inicial ced28ac765314dd3f28617f514e55577c71c6176 (144); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 82, 108, 119, 122, 132, 142–144. Decisão: deixar de refinar a massa absoluta por ordem de primos e aproveitar o cancelamento dentro de cada classe, sem exigir cancelamento ENTRE classes. A 119 já permite controlar a diferença assinada TOTAL; a novidade nesta dedução é uma norma mais forte, que admite máscaras arbitrárias de classes inteiras.

## 1. Enunciado

H=2n+1, L=log n, W=30v²(1-v)² no interior da janela, A(t)=sum_{d|t,d<sqrt(t)} lambda(d) log(t/d²). Escreva t=a²b, b livre de quadrados. Para a>=2 e p<q as duas menores âncoras de b, denote por C(a,p,q) a soma W(t)A(t) sobre os t dessa classe na janela, omega(b)>=4 par. Defina
    K_z=H^-1 sum_{a>=2,(a,Q_z)=1} sum_{z<p<q} |C(a,p,q)|,
    T_z=sum_{a>=2,(a,Q_z)=1} d_3(a)/a².
Q_z é primorial até z. Então, usando os lemas internos assinados 105–108 e o crivo unidimensional da 122,
    K_z << T_z + O_J(L^-J)   (J fixo arbitrário).
Em particular para z~D L, D>0 fixo, K_z=O_D(1/(L log L)). A 122 dá O_D(1/L) para a SOMA DOS MÓDULOS individuais; esta não é melhorada. A 119 dá controle da soma assinada TOTAL, que não implica esta norma. O novo orçamento vale para qualquer seleção de classes completas (a,p,q), ou pesos de módulo <=1 constantes em cada classe, inclusive seleção a posteriori. Não vale para máscaras dentro de uma classe. O resultado é sem RH, condicionado à validade da entrada interna assinada 105–108, ainda não auditada independentemente.

## 2. Corte pequeno: retenção do índice quadrático

Escolha c>0 fixo suficientemente pequeno na faixa da 108, c<=10^-5, Y=n^c, delta0=10^-5. Para a>n^delta0, a contagem de 122 (até n^(2/3) por H/a²+1; acima fixe b e há no máximo um a por b) e |A(t)|<=tau(t)log t=n^o(1) dão O(n^-delta0+o(1)) após divisão por H, inclusive na norma K. Para a<=n^delta0, q<=Y, não existe núcleo de exatamente dois primos, porque a²pq<=n^(2delta0+2c)<n². Portanto podemos usar a projeção de paridade da 108 sem subtrair semiprimos.

Para cada a,p,q agrupe U,pU,qU,pqU, com U de valorações pares nas âncoras, V=t/(pqU). A função tau(x)=max(0,min(2log p,log(pq)-|x|)) dá o coeficiente pela soma lambda(V)tau(log(U/V)) sobre os quartetos. Para paridade ímpar a soma é ZERO pela involução U,V, que preserva a,p,q e a região de t. Para a paridade par ela coincide com A(t). A bijeção U=g u² U1,V=g v² V1,a=g u v,b=pq U1V1, com g sf e gcd(g,b)=1, é a da 108. Não impomos paridade às variáveis antes do crivo. Mantemos a e os dois primos fixos até depois da projeção; tomar módulo entre classes não destrói a involução.

Releitura da 108(3–4): para cada tripla, camada 0<=s<2log p, e intervalo de produto de comprimento h<=H, o principal assinado de divisibilidade l1,l2 contém
    lambda(l2) h/(a²pq l1l2) sum_{L_-/l2<x<L_+/l2} lambda(x)/x.
O argumento da soma harmônica é >=n^.9995 a menos de constantes; por TNP de Möbius, convolução de Liouville e soma parcial, ela possui economia de log de toda ordem. Os coeficientes absolutos ponderados de J, A e do filtro quadrático custam no máximo O(log^4(2n)) na notação de 108. Somar h/(a²pq), as camadas, as triplas e p,q custa apenas potências fixas de log n (a série de d3(a)/a² converge). Portanto o principal assinado, mesmo com módulos por (a,p,q), é O_J(H L^-J).

Restos: use exatamente os cortes delta=eta=10^-4 da 108; o total de termos ponderados da expansão e a soma sobre triplas, âncoras e camadas custam n^(2c+delta0+delta+eta+o(1)), e cada erro de pisos O(n^.99+o(1)). O total normalizado tem economia de potência. A cauda f>n^delta do filtro de mu² é majorada pela mesma contagem de quadrados, com multiplicidade n^o(1) de representações. O congelamento dos extremos da banda custa n^o(1) por camada e tripla, pois variam no máximo 1 e D_eff V1>=n-O(D_eff). Todos esses erros podem ser somados em módulo antes de agregar classes. A comparação com 108 é importante: não estamos aplicando seu ENUNCIADO para Q móvel (ele só enuncia Q fixo); reutilizamos as estimativas por tripla antes da soma. Para Q_z, (a,Q_z)=1 e p,q>z são os únicos filtros adicionais, pois P^-(U1V1)>q implica coprimalidade com Q_z. Logo não há expansão em divisores de um primorial móvel.

No erro positivo de Bonferroni, preserve os sinais internos do filtro J e a densidade do crivo, exatamente como 108(4). A majorante por camada e tripla é
    << h (log(pq)-s)/(a²pq) V(q) exp(-b0 L/log q),
    V(q)=prod_{r<=q}(1-1/r)^2 << 1/log² q.
Integre s, obtendo 2log p log q, e superníveis de W (integração de comprimentos H). Some triplas SOMENTE com a>=2, (a,Q_z)=1: a soma dos pesos a^-2 fica <=T_z, em vez da constante zeta(2)^3 da 108. Assim o erro normalizado é
    << T_z sum_{q<=Y} exp(-b0 L/log q)/q
    <<_c T_z.
A primeira desigualdade usa sum_{p<q}log p/p<<log q. Para a segunda, agrupe q por cL/2^(j+1)<log q<=cL/2^j; a soma recíproca de primos por bloco é O(1), e os pesos decaem como exp(-b0 2^j/c). Este argumento não exige uma constante uniforme quando c cresce; c está fixo. A desigualdade triangular é aplicada DEPOIS da projeção ímpar dentro de cada classe e ANTES da soma de classes.

## 3. Segundo primo grande

Para q>Y, use 122(2), substituindo seu expoente fixo .001 por c e o corte a por n^delta0. A cardinalidade do núcleo é <=1+log((n+1)²)/log Y=O_c(1); o agrupamento de duas âncoras dá |A(t)|<<_c d(a²) log p, inclusive sobreposição. Como omega(b)>=4, p<=sqrt(n+1). Escreva b=pv, P^-(v)>Y; relaxe condições somente no majorante positivo. O crivo unidimensional da 122(2), nível Y, conta v no intervalo dilatado com principal <<H/(a²p log Y) e resto O(Y²). Basta usar sup W<=15/8. Multiplicando por d(a²)log p e somando p<=sqrt(n+1), o principal normalizado é <<_c sum_{a>=2,(a,Q_z)=1}d(a²)/a²<=T_z, pela estimativa de Mertens ponderada. O resto antes de normalizar é O(n^(1/2+delta0+2c+o(1)))=o(H L^-J). Como aqui até a soma de módulos individuais é controlada, ela domina a norma das classes. Isso termina a dedução, sem crivo bidimensional 122(4–5) para o principal assinado.

Pelo TNP, sum_{r>z}1/r²~1/(z log z); o produto de Euler prod_{r>z}(1-r^-2)^-3-1=T_z~3/(z log z). Para z~D L escolha J>=3. Não se afirma que a ordem de K_z seja ótima nem que a contribuição total tenha a mesma ordem inferior. R_Q é distinto e não foi melhorado.

## 4. Testes e fontes

Corpo de run em repeated_anchor_signed_norm_test.js executado duas vezes em V8, resultados idênticos:
{"limit":300000,"cases":93343,"even":58106,"odd":35237,"quartets":553690,"overlap":35104,"rough":1472}
Crivo SPF, enumeração independente dos divisores centrais e dos quartetos; comparação de exp(A) e exp da soma projetada via razões BigInt exatas para paridade par; anulação exata da projeção nos ímpares; verificação da bijeção e gcd(g,b)=1, inclusive sobreposição. Os casos incluem núcleos semiprimos (identidade algébrica geral) e ímpares; não simulam a região assintótica q<=n^c. Os testes NÃO certificam o crivo graduado, a discrepância assinada ou o TNP. Código commit 323b152ca3273ab027f1dcbca4c04534aaf260d5, blob a05131b017a47d193a9492ef879e2c9e3336f19b; conteúdo recuperado e conferido antes do registro desta etapa.

Fontes consultadas e páginas visualizadas: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Green–Tao, Quadratic uniformity of the Möbius function (2008), p.1864, eq.(1.1) para o TNP de Möbius, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf . Essas fontes não demonstram a entrada interna de discrepância assinada nem o crivo 107 automaticamente. A prova da retenção da escala por classe acima é uma dedução do caderno.

## 5. Saldo e limites

A economia de loglog n é em uma NORMA INTERMEDIÁRIA, não na massa absoluta da 122 nem na correção da 142. A norma controla simultaneamente seleções arbitrárias de núcleos quadráticos e âncoras; não apenas a diferença assinada global da 119. Dependência interna importante: 105–108 não foram integralmente reprovadas nesta etapa; o resultado deve ser auditado junto com elas. Não se reivindica prioridade científica. Sem melhora de R_Q, de E_Q/H<2, certificação Lean ou prova de Legendre/RH. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
