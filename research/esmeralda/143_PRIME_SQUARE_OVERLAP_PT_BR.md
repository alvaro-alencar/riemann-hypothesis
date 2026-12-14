# Etapa 143 — Isolamento absoluto do quadrado primo coprimo no setor superior

14/12/2026. HEAD inicial 104a5fba4a713901fce775c509786b6360d4eb2a (142), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas etapas 82,108,119,122,130,141–142. Em vez de mais refinamentos da correção, estimamos uma subclasse da MASSA original, retendo a divisibilidade adicional que acompanha sobreposição. Não é nova cota para todo E_Q.

## 1. Resultado
Notação 122/142: t=a²b, b livre de quadrados, omega(b)>=4 par, H=2n+1, L=log n, W=30v²(1-v)², v=(t-n²)/H na janela aberta, A(t)=sum_{d|t,d<sqrt(t)} lambda(d) log(t/d²). Q_z primorial até z>=2. Defina B_z como H^-1 sum W(t)|A(t)| nos t coprimos a Q_z com a>=2, EXCLUINDO apenas a=r primo e r não dividindo b.
Para 2<=z<=Y=n^.001, obtemos
    B_z << log(2+L)/(z² log² z) + 1/(z² log z) + n^(-1/2000).
Em particular, z~D L, D>0 fixo, B_z=O_D(1/(L² log L)). Assim, no setor superior repetido de 122 (O_D(1/L)), só é necessário conservar os t=r²b com r primo coprimo a b para atingir erro absoluto O_D(1/(L² log L)). A classe conservada não foi estimada mais fortemente. A cota é incondicional quanto a RH, reutilizando o crivo e a discrepância da 122.

## 2. a composto
O argumento positivo de 122(1) vale com qualquer subconjunto de a, pois sua densidade 1/a² é preservada. Marque dois fatores primos de a (podem ser iguais), a=r s c. Como d3(r s c)<=9 d3(c) (razão local de binomiais para cada primo acrescentado <=3), a série sobre Omega(a)>=2 é <=9(sum_{r>z}r^-2)^2 prod_{r>z}(1-r^-2)^-3 <<1/(z² log² z), por Chebyshev e soma parcial. Multiplicar por 1+sum_{p<=Y}1/p << log(2+L) e conservar a cauda da 122 prova a primeira parcela.

## 3. a=r primo dividindo b: incidência adicional
Descarte r>Y por contagem de representações da 122: até n^(2/3) some H/r²+1 e acima fixe b; tau(t) log t=n^o(1). Custo normalizado O(n^(-1/2000)). Se p<q são os dois menores primos de b, agrupe quartetos da 122. Na bijeção U=g u² U1,V=g v² V1, a=g u v, necessariamente g=1 pois g é coprimo a b; (u,v)=(r,1) ou (1,r). Caso r>q, r divide U1V1, e caso r<=q ele é uma das duas âncoras. Nenhuma independência probabilística é postulada.

Para q<=Y, use a camada tau>s de 122(3) e a banda L_s,R_s. A integral do comprimento logarítmico da banda é 2log p log q+2log p log((n+1)/n) << log p log q. Para r=p ou r=q, 122(4–5) dá a majorante por tripla e par, normalizada, C log p/(r² p q log q), mais os restos originais. Para r>q, conserve a condição r|U1V1, majorando por 1_{r|U1}+1_{r|V1}. Em cada uma das duas expansões do crivo, como r>q, os divisores l1,l2 antes do novo filtro são coprimos a r. Basta substituir um deles por r l_i. O principal de cada termo é exatamente dividido por r e a forma quadrática conserva seu mínimo 1/G2(q). Logo a majorante principal acima ganha um fator 2/r.

Revisão de faixa: agora l1l2<=q^4 r<=n^.005, cada l_i<=n^.003; L_s>=n/(p q r²), de modo que j>>n^.993, j<=n+1; D0=r²pq<=n^.004. Em segmento diádico a segunda derivada da fase k T/(D0 l1 l2 j) fica entre c k n^(-1.009) e C k n^(-.979), comparável no segmento. Van der Corput II dá O(n^.511 sqrt(k)+n^.505/sqrt(k)) usando j<=n+1. Erdős–Turán com corte n^1/4 mantém O(n^.75 log(2n)) para os pisos, pois .511+.125<.75. O erro harmônico continua O(1). A expansão dos pesos de Selberg da 122(5) custa O(q² n^o(1)) termos ponderados, mais o fator fixo 2, não r. Some as duas triplas, r,p,q<=Y e camadas de altura O(log n): erro total O(n^.755+o(1)) antes de normalizar. Usamos sup W<=15/8. O fator 2/r aplica-se à forma quadrática ANTES de descartar sinais internos, não a uma soma assinada de Liouville.

Agora somamos as três classes. Se r=p, sum_{q>r}1/(q log q)<<1/log r, então principal << sum_{r>z}r^-3. Se r=q, sum_{z<p<r}log p/p<<log r, mesmo resultado. Se r>q, a soma principal é
    << sum_{r>z} r^-3 sum_{z<q<r} (1/(q log q)) sum_{z<p<q} log p/p
    << sum_{r>z} r^-3 sum_{z<q<r}1/q
    << (1/log z) sum_{r>z} (log r)/r³
    << 1/(z² log z).
Usamos também sum_{r>z}r^-3<<1/(z² log z) por Chebyshev. A restrição p,q<=Y pode ser removida nas séries positivas.

## 4. q grande
Se q>Y e r<=Y, necessariamente p=r. Como em 122(2), omega(b) é limitada por constante absoluta e |A(t)|<<log r (d(r²)=3). Escreva b=r v, P^-(v)>Y. A janela para v é n²/r³<v<(n+1)²/r³. O crivo unidimensional da 122 com nível Y dá contagem <<H/(r³ L)+Y². Relaxamos liberdade de quadrados e demais condições somente em majorante positiva. Somando log r, o principal normalizado é O(1/(L z²)) por Chebyshev; o resto O(Y³ log n/H). Isso conclui a cota. Não precisamos de uma assíntota de primos em intervalos curtos. Se z>Y, toda a classe cai na cauda, mas o enunciado é restrito a z<=Y.

## 5. Testes e fontes
Corpo run de prime_square_overlap_test.js executado duas vezes em V8, com saída:
{"repeated":18132,"compositeCore":3616,"primeDisjoint":5282,"primeOverlap":9234,"first":7206,"second":1749,"tail":279,"quartets":74808,"densityChecks":15,"markChecks":16000}
Crivo SPF até 500000; classificação dos inteiros superiores repetidos; nos 9234 casos de sobreposição com a primo, a identidade dos quartetos foi verificada por produtos racionais exatos BigInt e a condição de incidência por divisibilidade inteira. As 15 verificações CRT com e coprimo a r testam as densidades 1/r,1/r,2/r-1/r²; 16000 verificações do fator d3. Não são testes da estimativa analítica assintótica. Não houve execução separada em Node.
Fontes primárias conferidas visualmente: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305, eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . O crivo dimensional e a desigualdade de van der Corput são entradas da 122; não se atribui o resultado novo a esses artigos.

## 6. Decisão e limites
Isolar o quadrado de um primo coprimo ao núcleo é agora justificável com erro absoluto menor em todos os setores superiores simultaneamente, não só cardinalidade quatro (141). A cota de 142 para a correção tem outro objeto. A massa do núcleo livre de quadrados, o termo conservado r²b e a contribuição semiprima não foram melhorados; R_Q é distinto e não melhorado. Não há E_Q/H<2, certificação Lean, revisão independente da entrada 122 ou reivindicação de prioridade. Legendre e RH permanecem abertas. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
