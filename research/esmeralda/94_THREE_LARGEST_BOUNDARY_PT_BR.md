# Etapa 94 — Ressonância dos três maiores fatores e segunda economia logarítmica na fronteira

12/12/2026. HEAD inicial 40013f8a4b2800b2a0da50c05a9642dcfeb93132 (93); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 35,40,64,82,83,92,93; 49–51 e 84–90 consultadas na continuidade. A etapa 93 economizava um logaritmo usando a banda dos dois maiores primos. Aqui uma anulação de diferenças finitas restringe os TRÊS maiores, e uma aplicação adicional de differencing à fase recíproca permite crivar os dois fatores restantes mesmo com o terceiro fixado até sqrt(n+1). Resultado incondicional quanto a RH, não depende de 65/77; a prova em texto permanece sujeita a revisão independente.

## 1. Resultado

Mantenha X=n²,H=2n+1,N=n+1,W(t)=30v²(1-v)² em v=(t-X)/H na janela aberta, zero fora. Para t livre de quadrados com r=2m>=6 fatores, A(t)=sum_{h|t}lambda(h)(log t-2log h)_+. B_r(n,delta;Q) é a soma de W(t)|A(t)| sobre esses t na janela, P^-(t)<=n^delta, (t,Q)=1.

Fixe r par >=6, b=1/(10000r). Uniformemente em Q arbitrário, 0<delta<=b e n suficientemente grande,

    B_r(n,delta;Q)/H
        <<_r delta (1+log(1/delta))^(r-5)
             + n^(-7/1000) log^7(2n).                       (1)

A etapa 51 tinha potência r-3, e a 93 tinha r-4. Aqui a potência é r-5, em particular LINEAR no log para seis fatores, em vez de quadrática ou cúbica. A faixa em delta é menor e o resto de potência pior; tomar o mínimo com 51/93. Não reivindicamos melhoria para r=4 (o novo cancelamento exige ao menos dois pesos no grupo pequeno), r crescente ou para a massa assinada global.

## 2. Suporte dos três maiores

No modelo de pesos positivos ordenados a_1,...,a_r, defina T=sum a_i, S=sum dos r-3 menores, x<=y<=z os três maiores. Fixe os sinais dos três maiores na soma alternada de partes positivas que define A. O argumento de cada parcela é L+sum de sinais dos pesos pequenos, com L=±x±y±z. Se |L|>=S, todos os argumentos têm o mesmo sinal (zero permitido). A parte positiva é então zero ou uma função afim dos r-3 indicadores. A soma alternada de uma função afim em pelo menos dois indicadores é zero. Portanto A!=0 implica que algum |L|<S. O mínimo dos oito módulos é |x+y-z|, pois x<=y<=z e as outras possibilidades, a menos de sinal global, são x+y+z, z+y-x e z+x-y. Consequentemente

    A!=0 => |x+y-z|<S
           => T/2-S < x+y < T/2,
              T/2-S < z   < T/2.                           (2)

As desigualdades são estritas: x+y=(T-S+(x+y-z))/2 e z=(T-S-(x+y-z))/2. Para t=d c p q, onde c<p<q são os três maiores primos, d o produto dos r-3 menores, (2) implica

    sqrt(t)/d < c p < sqrt(t),  sqrt(t)/d < q < sqrt(t).

Em particular n/(dc)<p<N/c e c<sqrt(N). Essa banda de p tem largura logarítmica log d+log(N/n). Esta é uma restrição NOVA em relação à banda da etapa 93 quando o menor dos três fatores grandes pertence ao conjunto de primos pequenos que aquela etapa congelava.

## 3. Crivo de pares com uma âncora até sqrt(N)

Provamos, uniformemente para 2<=d<=n^(1/10000), 1<=c<=sqrt(N), e subintervalos J=(Y1,Y2] da janela de comprimento h',

    #{p,q primos: n/(dc)<p<=N/c, dcpq in J}
       << h' log d/(dc log² n)
          + (n/c) n^(-8/1000) log^5(2n).                   (3)

Para o majorante relaxamos a ordem q>p. A prova estende a etapa 93, que tratava apenas c=1. Ponha R0=n/(dc), B=N/c, D=floor(n^(1/1000)). Os primos p e q da região são >D para n grande: p>R0>>n^(.4999) e q>=n²/(dc B)>>n^(.9999). Para divisibilidades l1,l2<=D², conte pares inteiros a,b com R0<a<=B, l1|a, l2|b e dcab em J. A fórmula exata é

    C(l1,l2)=sum_{R0<a<=B,l1|a}
       [floor(Y2/(dc a l2))-floor(Y1/(dc a l2))].

O termo sem pisos é h' log(B/R0)/(dc l1 l2)+O(1), pela estimativa harmônica no intervalo de a=l1 j; o erro é O(h'/(dc l2 R0))=O(1).

### Economia de potência na discrepância

Em um bloco diádico a~P, R0/2<=P<=B, ponha L=P/l1, F=ell Y/(dc l2 P) para Y=Y1 ou Y2, 1<=ell<=floor(n^(1/50)). A fase em j é f(j)=ell Y/(dc l1 l2 j), j~L. Uniformemente

    n^(.4979) << L << n/c <= n,
    n^(.9979) << F << n^(1.02).

A cota inferior de F usa P<=N/c; a superior usa dcP>=n/2. A aplicação DIRETA da segunda derivada a f pode perder a economia necessária ao somar sobre c até sqrt(N). Usamos uma diferença adicional.

Para R=floor(n^(1/20))<=L, a desigualdade de Cauchy aplicada à soma de R translações da sequência e(f(j)), estendida por zero fora do subintervalo, dá

    |sum e(f(j))|²
       << L²/R + (L/R) sum_{h=1}^{R-1}
                   |sum_j e(f(j+h)-f(j))|.

De fato R vezes a soma original é a soma de todas as translações; a energia interna expande em R diagonais e 2(R-h) correlações; o suporte da soma transladada tem tamanho O(L+R). A interseção dos suportes de uma correlação é um intervalo. Como f''' tem sinal constante e módulo comparável a F/L³ nesse bloco (inclusive as translações admissíveis), a segunda derivada da diferença tem módulo comparável a hF/L³, com constantes absolutas. Pelo teste de segunda derivada de van der Corput,

    |sum_j e(f(j+h)-f(j))|
        << sqrt(hF/L) + L^(3/2)/sqrt(hF).

Somando h e extraindo a raiz,

    |sum e(f(j))|/L
        << R^(-1/2) + (RF/L³)^(1/4) + (L/(RF))^(1/4)
        << n^(-1/100).

Verificação numérica dos expoentes, com folga para constantes: primeiro termo expoente -.025; segundo <=(1.07-3*.4979)/4=-.105925; terceiro <=(1-1.0479)/4=-.011975. A dedução vale para qualquer subintervalo do bloco, inclusive pequeno, pois L é uma cota de comprimento e não precisa ser o comprimento exato do suporte.

Erdős–Turán com corte floor(n^(1/50)) dá discrepância absoluta O(L n^(-1/100) log(2n)) em cada bloco. Integrar as contagens de superníveis das partes fracionárias controla a diferença entre a soma de partes fracionárias e metade da quantidade de termos. Somando os blocos, a soma de L é O(n/c) (série geométrica). Logo

    C(l1,l2)=h' log(B/R0)/(dc l1 l2)
                + O((n/c) n^(-1/100) log(2n)).

### Crivo quadrático

Reutilizamos a derivação completa da etapa 93: para e livre de quadrados, a expansão de 1_{e|ab} em 3^omega(e) termos de divisibilidade separada dá densidade g(e)=prod_{l|e}(2/l-1/l²). A forma quadrática de Selberg com suporte <=D, lambda_1^sieve=1 e |lambda_i^sieve|<=1 vale 1 para os pares de primos >D e é não negativa para os demais. A diagonal é 1/G_2(D), G_2(D)=sum_{e<=D} mu²(e)prod_{l|e}g(l)/(1-g(l))=(1/2)log² D+O(log(2D)). A derivação por inversão e convolução foi explicitada na etapa 93; aqui a única mudança é o novo erro de contagem C(l1,l2), uniforme em l1,l2<=D². O erro somado é

    << (n/c)n^(-1/100) log(2n) D² log^4(2D)
     << (n/c)n^(-8/1000) log^5(2n),

usando 3^omega([i,j])<=3^omega(i)3^omega(j) e sum_{i<=D}3^omega(i)<<D log²(2D). Como log(B/R0)=log d+O(1/n), obtemos (3). Integração dos superníveis intervalares de W conserva a integral 1 e substitui h' por H, com fator absoluto no resto. Nenhuma hipótese de distribuição pontual de primos em intervalos curtos.

## 4. Aplicação aos dois setores extremos do corte pequeno

Corte em y0=n^b; escreva s=# de fatores <=y0. A condição A!=0 exclui s>=r-1, como em 51/93. A cota 49/84 é |A|<=K_r log p_1, K_r=2 binom(r-2,r/2-1). Para s<=r-4, use o crivo unidimensional da 51 com nível floor(y0). Seu principal dividido por H é O_r(delta(1+log(1/delta))^(s-1)), e o resto O_r(n^(rb-1)log(2n)). A estimativa de reciprocidade é a da etapa 51, por faixas diádicas em log p_1. Resta s=r-3 e s=r-2.

**s=r-3:** d é o produto de TODOS os pequenos, c o menor dos três grandes. Por (2), y0<c<sqrt(N), e d<=n^(1/10000). Fixe d,c, aplique (3), multiplique por K_r log p_1 e some c primo. Pelo TNP e soma parcial, sum_{y0<c<=sqrt(N)}1/c<<_r 1 (b fixo). Assim o principal é

    <<_r (1/log² n) sum_d log p_1 log d/d.

Pela etapa 93, seção 4, com s=r-3, isso é O_r(delta(1+log(1/delta))^(s-2))=O_r(delta(1+log(1/delta))^(r-5)). O erro normalizado é O_r(n^(-79/10000)log^6(2n)), pois há <=n^(1/10000) inteiros d, a soma em c de 1/c é limitada e log p_1<=log n.

**s=r-2:** escreva e produto de TODOS os pequenos, c=P^+(e), d=e/c. Então d tem r-3 fatores, c é o terceiro maior e (2) vale novamente. Fixe e (portanto d,c) e aplique (3). Agora o principal é

    <<_r (1/log² n) sum_e log p_1 log(e/P^+(e))/e.           (4)

A largura não contém o logaritmo do maior fator pequeno! Essa exclusão é essencial. O resto normalizado é O_r(n^(-79/10000)log^6(2n)), pelo número de e<=n^(1/10000) e 1/c<=1.

## 5. Segunda economia de momento

Para (4), fixe p_1, u=log p_1/log n, k=s-1, L(u)=1+log(b/u). Escreva v_i=log q_i/log n, q_i os k fatores seguintes ordenados. A soma de seus logaritmos exceto o maior é <=sum_{i<j}min(v_i,v_j): cada fator não máximo aparece ao menos no par com um máximo. Logo a soma ponderada do log de e/P^+(e), normalizado por log n, sobre os k fatores distintos é majorada por

    u M^k/k! + P_2 M^(k-2)/(k-2)!,
    M=sum_{p_1<q<=y0}1/q << L(u),
    P_2=sum_{p_1<q<h<=y0} (log q/log n)/(qh).

Temos P_2<<b uniformemente em p_1,n: agrupar q por 2^(-j-1)b<log q/log n<=2^(-j)b, j>=0, dá massa ponderada sum log q/(q log n)<<2^(-j)b; para cada q a massa dos h>q é O(1+j) por soma parcial de theta(x)<<x. A série em j converge. O primeiro termo é também O_k(b L(u)^(k-2)), pois x(1+log(1/x))² é limitado para 0<x<=1. Portanto a soma interna é O_r(b L(u)^(s-3)). Agrupar o p_1 em 2^(-j-1)delta<u<=2^(-j)delta como em 51/93 dá a cota de (4) O_r(delta(1+log(1/delta))^(s-3)). Para s=r-2 o expoente é r-5. Somando as três regiões e os restos, com folga para logs, obtemos (1). Todos os majorantes retiram Q apenas em parcelas não negativas. A constante depende de r; nenhum limite em delta variável foi trocado com n.

## 6. Fontes, testes e limitações

Conferidos visualmente nesta rodada: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305 eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . Para Erdős–Turán consultamos a eq.(1.2) no texto indexado de J. J. Holt, On a form of the Erdős–Turán inequality, Acta Arithmetica 74 (1996), https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7415.pdf ; a abertura direta do PDF falhou. A fonte primária contextual do crivo é Selberg, The general sieve-method and its place in prime number theory, ICM 1950, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 , trecho indexado recuperado, sem leitura integral. O differencing foi derivado acima; a diagonal de crivo é a demonstração explícita da etapa 93. Não se atribui a nova dedução aos autores clássicos.

Executado o corpo run de three_largest_boundary_test.js em V8 antes de publicar a mesma representação textual. Saída:
{
  "vectors": 5267,
  "terms": 2003280,
  "nonzero": 4765,
  "excluded": 263,
  "strictBand": 4765,
  "physical": 260,
  "physicalNonzero": 259,
  "physicalExcluded": 1,
  "physicalTerms": 353600,
  "physicalBands": 259,
  "floorCases": 300,
  "floorPairs": 107518,
  "momentCases": 1441,
  "momentSubsets": 55268,
  "differenceCases": 250,
  "budgetChecks": 5,
  "obstruction": -4
}

Os testes enumeram vetores de pesos inteiros e amostras determinísticas, calculam A por todos os subconjuntos, conferem o suporte estrito e o contramodelo r=4. Nas configurações de primos reais, a comparação é por BigInt e o sinal zero é certificado pela fatoração única dos expoentes de exp(A). A contagem de pisos é comparada por enumeração em janelas pequenas, fora da escala assintótica de d. As desigualdades de momentos são testadas com pesos e massas inteiros artificiais. A identidade de energia do differencing e Cauchy são verificadas exatamente em sequências reais inteiras; os cinco orçamentos de expoentes são verificados em unidades de 1/10000. Esses testes não certificam a discrepância assintótica, os teoremas clássicos, a validade global da prova ou Lean. Não houve execução Node separada.

Decisão metodológica: em vez de um crivo tridimensional completo, usamos uma âncora fixa e um segundo passo de differencing, preservando a banda de ressonância e a exclusão do maior fator pequeno. O ganho é uma segunda economia logarítmica na fronteira de cada setor par fixo r>=6, sem rugosidade mínima. O corte b e o resto são piores que os da etapa 93. Não houve melhoria dos quadrados próprios (82/83 permanecem as cotas de referência), semiprimos, revisão independente, originalidade científica ou limiar efetivo. Falta controlar a compensação assinada de E_Q e provar E_Q/H<2 com margem fixa. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
