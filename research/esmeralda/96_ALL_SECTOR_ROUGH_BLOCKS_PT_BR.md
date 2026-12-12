# Etapa 96 — Crivo de todos os blocos, sem corte no número de fatores

12/12/2026. HEAD de partida 165b1eca9f787c5c600b024be63bb90a66ee1d68 (95), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas integralmente 94,95,93,82,83; consultadas 35 e 84. A 95 obteve fronteira linear por setor fixo, mas suas constantes impedem passar diretamente a uma soma de setores crescente. Aqui mudamos a ordem da contagem: somamos TODOS os termos trapezoidais, crivando os dois blocos diretamente no segundo menor primo, sem extrair todos os fatores pequenos. A perda de cancelamento é explícita. Resultado incondicional quanto a RH, independente de 65/77; não é prova de Legendre/RH.

## 1. Enunciado

X=n², N=n+1, H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H na janela e zero fora. A(t)=sum_{h|t} lambda(h)(log t-2log h)_+. Escreva P1(t)<P2(t) para os dois menores primos de t livre de quadrados com omega(t) par >=4. Seja

    T(n,z,w;Q)=sum W(t)|A(t)|,

sobre esses inteiros, X<t<N², z<P1(t)<=w, (t,Q)=1. Nenhum limite superior no número de fatores é imposto. Fixe b=1/200, Y=n^b. Para 1<=z<=w<=Y, obtemos a cota finita, uniforme em z,w,Q,

    T/H <= sum_{z<p<=w} sum_{p<q<=Y}
                  [2 log p log q + 2 log p log(N/n)]/(p q G2(q))
            + C_b/log n sum_{z<p<=w} log p/p
            + O(n^(-23/100) log^6(2n)),                       (1)

onde p,q primos e G2(D)=sum_{e<=D} mu²(e)prod_{l|e}(2/l-1/l²)/(1-2/l+1/l²)=(1/2)log² D+O(log(2D)). O primeiro termo da direita corresponde a P2<=Y; o segundo a P2>Y. As constantes são independentes de omega(t) e Q. Em particular, por soma parcial,

    T/H <<_b sum_{z<p<=w} 1/p + n^(-23/100) log^6(2n).        (2)

Para 0<c<=delta<=b FIXOS, a parte T_low com P2<=Y satisfaz a nova cota explícita

    limsup_{n->infty} sup_Q T_low(n,n^c,n^delta;Q)/H
      <= 4[log(delta/c) - (delta-c)/b].                        (3)

A parte com P2>Y é <=C_b(delta-c)+o(1). Para toda a massa absoluta T_all(n,z;Q) dos mesmos setores com P1>z (sem limite w), resulta

    T_all/H <<_b 1 + sum_{z<p<=Y} 1/p
                  + n^(-23/100)log^6(2n),                    (4)

com soma vazia se z>=Y, para n suficientemente grande. Logo a família completa de setores, com z=n^c, tem majorante O(1+log(1/c)), não a ordem O(1/c) obtida somando diretamente a série exponencial da 84. Para z=1, sem rugosidade mínima, temos

    limsup_{n->infty} sup_Q T_all(n,1;Q)/(H log log n) <= 4.   (5)

E, primeiro n->infinito para c fixo, depois c->0,

    limsup_{c->0} [limsup_{n->infty} sup_Q T_all(n,n^c;Q)/H]
                     /log(1/c) <= 4.                        (6)

As cotas referem-se à soma absoluta de todos os setores pares livres de quadrados com >=4 primos. Não incluem semiprimos nem inteiros com fatores repetidos. São superiores, não inferiores nem assíntotas da massa real. Para qualquer subconjunto de setores as mesmas cotas continuam válidas.

## 2. Contagem simultânea de todos os setores

Fixe p=P1(t), q=P2(t), d=pq, a=log p, h0=log q. A identidade da 95, provada por agrupamento dos quatro estados dos dois menores fatores, dá

    A(t)=sum_{U V=t/d, U,V coprimos} lambda(U) tau(log(U/V)),
    tau(x)=max(0,min(2a,a+h0-|x|)).

Aqui t é livre de quadrados; U,V ordenados percorrem exatamente os subconjuntos complementares dos demais fatores, incluindo 1. O sinal lambda(U)=(-1)^omega(U) é mantido até a aplicação da desigualdade triangular. Portanto |A(t)|<=sum_{U,V} tau(log(U/V)). Cada testemunha (t, subconjunto) determina (p,q,U,V) unicamente, e vice-versa no conjunto físico. Não se multiplica pela constante binomial de cada setor. Ao relaxar liberdade de quadrados, coprimalidade de U,V, paridade e número de fatores, só aumentamos uma soma não negativa. Todos os fatores de UV excedem q.

Para 0<=s<2a, a condição tau(log(U/V))>s é equivalente a

    sqrt(t)/d * exp(s/2) < U < sqrt(t) * exp(-s/2).

Na janela, majoramos esse intervalo por R_s<U<=B_s, R_s=n exp(s/2)/d, B_s=N exp(-s/2). A largura logarítmica é a+h0-s+log(N/n), sempre positiva pois h0>=a. Esta integração por camadas evita substituir a amplitude trapezoidal por seu máximo em todo o suporte. A área logarítmica da banda em U é

    integral_0^(2a) log(B_s/R_s) ds
        = 2a h0 + 2a log(N/n).                               (7)

O fator 2a h0, e não 2a(a+h0), preserva a forma exata do trapézio.

## 3. Crivo de pares no segundo menor primo

Para p<q<=Y, d=pq<=n^(2b)=n^.01. Para qualquer s acima, R_s>=n/d, B_s<=N. Em subintervalo J=(Y1,Y2] da janela, h'=Y2-Y1, o número de pares inteiros U,V>0 com dUV em J, R_s<U<=B_s e P^-(UV)>q é

    <= h' log(B_s/R_s)/(d G2(q)) + O(n^(3/4) q² log^5(2n)).  (8)

Revisão analítica da 93/95, agora com D=q (não Y): para l1,l2<=D², a contagem de l1|U,l2|V é soma sobre U=l1 j na banda de floor(Y2/(d U l2))-floor(Y1/(d U l2)). A parte real é h' log(B_s/R_s)/(d l1 l2)+O(1), pois h'/(d l2 R_s)=O(1). Em cada bloco U~P, P>=R_s/2, P<=N, a fase ell Y_i/(d l1 l2 j) tem segunda derivada comparável a ell Y_i l1²/(d l2 P³). Van der Corput fornece

    |sum exp(2pi i ell Y_i/(d l1 l2 j))|
          << sqrt(ell n)+ n^(1/2+2b)/sqrt(ell),

já que dP>=n/2, d<=n^(2b), l2<=n^(2b), Y_i~n². Erdős–Turán com K=floor(n^1/4) dá erro O(n^3/4) por bloco (termos n^.75,n^.625,n^.51). A integração da discrepância para partes fracionárias e soma dos blocos dá erro O(n^3/4 log(2n)), uniforme em s,J,l1,l2.

Para e livre de quadrados, a inclusão-exclusão 1_{l|UV}=1_{l|U}+1_{l|V}-1_{l|U,V} dá densidade g(e)=prod_{l|e}(2/l-1/l²) e erro multiplicado por 3^omega(e). Os pesos de Selberg da 93, suporte e<=q, xi_1=1, |xi_e|<=1, dão um majorante quadrático igual a 1 nos pares rugosos acima de q, inclusive q pequeno. A diagonalização por y_r=sum_{r|i}xi_i g(i) dá forma sum y_r²/h(r), h(r)=mu²(r) prod g/(1-g); escolher y_r=mu(r)h(r)/G2(q) e inverter fornece 1/G2(q). O limite |xi_e|<=1 segue incluindo os divisores de e nos termos do denominador, como demonstrado em 93. A convolução de h com a inversa de tau(j)/j tem fatores locais (1+h(l)l^-s)(1-l^(-1-s))² de valor 1 em s=0, coeficientes não constantes O(l^-2) e soma absoluta com peso log² j finita. A soma de tau(j)/j é (1/2)log² D+O(log(2D)), por somas harmônicas. Isso dá G2(D)=(1/2)log² D+O(log(2D)), e G2(D)>>log² D para todo D>=2 por positividade e assíntota. O erro agregado sobre os pesos é O(n^3/4 log(2n) sum_{i,j<=q}3^omega([i,j]))=O(n^3/4 q² log^5(2n)). Assim (8) segue sem distribuição de primos em intervalos curtos.

Integre os superníveis de W (intervalos de comprimento h', com integral total dos comprimentos H) e os de tau (s acima). Por (7) resulta

    sum_{U,V:P^-(UV)>q} W(dUV) tau(log(U/V))
      <= H [2a h0+2a log(N/n)]/(d G2(q))
                     + O(a n^3/4 q² log^5(2n)).

O erro somado sobre p<q<=Y é O(n^(3/4+4b)log^6(2n))=O(n^.77 log^6(2n)), pois há <=Y² pares, q²<=Y² e a<=log n. A divisão por H prova a primeira parcela de (1). Para P2>Y, e P1=p<=Y, t=pv, P^-(v)>Y; r<=1+log(N²)/(b log n)<=1+4/b. Assim a cota trivial da própria identidade |A|<=2^(r-1)log p é <=C_b log p. Use o crivo unidimensional da 84 com D=floor(Y), G(D)=log D+O(1), para o cofator v: principal <=C_b H/log n sum log p/p e erro O_b(n^(3b)log(2n)), absorvido no resto. Isso fecha (1) sem qualquer corte de setores por M. Todos os filtros Q foram retirados apenas em somas positivas.

## 4. Limites e comparação

Por TNP (Selberg 1949, eq.1.1) e soma parcial, a cauda

    sum_{q>p} 1/(q log q) ~ 1/log p,

com majorante C/log p para todo p>=2. Como G2(q)>>log² q, o termo duplo de (1) é <<sum 1/p, incluindo a parcela log(N/n). O termo de crivo 1D também é <<_b sum 1/p. Isto prova (2).

Para c,delta fixos positivos, G2(q)=(1/2+o(1))log² q uniformemente q>n^c, e o termo log(N/n) é desprezível. A medida de recíprocos de primos sum_p (1/p) delta_{log p/log n} em compactos positivos converge fracamente a du/u pelo TNP e soma parcial. Produtos de medidas convergem e as fronteiras lineares têm medida nula; diagonais de p=q têm massa o(1). Portanto o primeiro termo de (1) converge a

    4 integral_{c<=u<=delta, u<=v<=b} (u/v) du/u dv/v
      = 4 integral_c^delta (1/u-1/b) du,

que é (3). O termo de crivo 1D usa (1/log n)sum_{n^c<p<=n^delta}log p/p -> delta-c. Para P1>Y, a etapa 84 com z=Y e M=2 dá O_b(H): L_Y(n) limitado por TNP, série exponencial convergente, resto o(H). Somando a (1), obtemos (4). Essa prova não exige que o parâmetro M da cauda cresça ou seja escolhido em função de c.

Para (5) e (6), fixe P0 grande, antes de tomar n->infinito. Uniformemente p>=P0, a soma interna do termo principal é <=(4+epsilon(P0))/log p depois de extrair log p/p, com epsilon(P0)->0, por G2(q)~(1/2)log² q e a cauda de recíprocos ponderados. Os p<P0 custam O_P0(1), e os demais setores com P2>Y ou P1>Y custam O_b(1) por (1) e 84. A soma de 1/p até Y é ~log log n pelo TNP e soma parcial. Isso prova (5) deixando P0->infinito depois do limsup. Para (6) pode-se usar diretamente (3) com delta=b e a parcela O_b(1). A comparação O(1/c) da 84 refere-se à soma DIRETA de seu majorante fatorial, pois sum_{j>=1} log(1/c)^j/j! = 1/c-1; não se afirma que todas as outras combinações de cotas anteriores sejam piores.

## 5. Fontes e testes

Conferidos visualmente nesta rodada: Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305 eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; Erdős e Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . A forma quadrática específica foi deduzida em 93, e revisada aqui; as novas estimativas não são atribuídas aos autores clássicos. Não usamos a aparente gralha da eq.(1.4) de Selberg.

O corpo run de all_sector_rough_blocks_test.js foi executado efetivamente em V8 nesta rodada. Saída:
{
  "vectors": 900,
  "weightTerms": 982080,
  "partitions": 245520,
  "areaChecks": 1800,
  "physical": 245,
  "physicalTerms": 87056,
  "physicalPartitions": 21764,
  "layerChecks": 21764,
  "windows": 10,
  "windowIntegers": 16260,
  "windowComposites": 1587,
  "windowWitnesses": 1530,
  "aggregateChecks": 1530,
  "exactFloorCases": 300,
  "roughPairCases": 300
}

Os testes verificam o coeficiente direto por todos os subconjuntos, a identidade trapezoidal, o majorante triangular, a área por integração exata por partes lineares e a largura integrada por somas inteiras. Nos primos reais, exp(A) e exp(tau) são razões BigInt, com testes de nível s=log k via desigualdades inteiras estritas e da identidade assinada. As dez janelas testam injeção e cobertura no conjunto relaxado de pares, usando corte q<=31 deliberadamente maior que n^b nessa escala; a fatoração é por divisão de teste e os produtos estão abaixo do limite inteiro exato. Pisos e inclusão-exclusão são verificados por enumeração. Não se testou a assíntota do crivo, a distribuição de primos ou Lean; não houve execução separada em Node.

## 6. Limites e decisão

A decisão foi evitar a circularidade entre as constantes da fronteira 95 e o corte da cauda 84, por uma contagem global direta. A cota em baixa rugosidade melhora qualitativamente a dependência no corte de todos os setores, mas o majorante logarítmico ainda DIVERGE quando c->0; portanto não se demonstra que a fronteira absoluta inteira seja o(H) uniformemente em setores crescentes. A cota (3) permite retirar uma faixa estreita de log(delta/c) a custo controlado, mas não permite retirar todo o intervalo até zero por soma dessas cotas. Para obter E_Q/H<2 é necessário preservar cancelamento assinado (a desigualdade triangular em seção 2 é o ponto de perda), ou obter informação adicional de distribuição. Não houve melhoria de quadrados próprios (82/83), semiprimos, fatores repetidos, limiar efetivo, revisão independente, originalidade científica estabelecida ou certificação Lean. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
