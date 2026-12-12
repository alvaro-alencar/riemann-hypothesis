# Etapa 95 — Partição em dois blocos rugosos e remoção integral da perda logarítmica na fronteira

12/12/2026. HEAD inicial confirmado dcd47d0bc120b56cdb49857399876c89d1ac68f2 (94), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,49,51,82,83,93,94. A etapa 94 tentava preservar a banda dos três maiores fatores. A decisão nova é NÃO crivar os quatro ou mais maiores primos individualmente: crivar dois produtos de fatores grandes, aproveitando a partição em dois blocos quase equilibrados que já está implícita na identidade trapezoidal. Isso evita acumular erros de discrepância nas âncoras grandes. Resultado incondicional quanto a RH, independente de 65/77, sujeito a revisão independente.

## 1. Enunciado

Sejam X=n², N=n+1, H=2n+1, W(t)=30v²(1-v)² para v=(t-X)/H em [0,1] e zero fora. Para t livre de quadrados com r=2m>=4 fatores, A(t)=sum_{h|t}lambda(h)(log t-2log h)_+. B_r(n,delta;Q) é a soma W(t)|A(t)| sobre t na janela aberta, omega(t)=r, P^-(t)<=n^delta, (t,Q)=1.

Fixe r par >=4, b=1/(100r). Uniformemente em Q arbitrário, 0<delta<=b, e n suficientemente grande (dependendo apenas de r),

    B_r(n,delta;Q)/H <<_r delta + n^(-6/25) log^6(2n).       (1)

A fronteira tem agora termo principal LINEAR em delta, sem potência de log(1/delta), para TODOS os setores pares fixos. Em seis fatores, a perda restante de 94 foi eliminada. Em r=4 o termo principal já era linear em 93; aqui a ordem do resto também melhora. A faixa de delta é a de 93, cem vezes a de 94. Não se reivindicam constantes efetivas calculadas nem uniformidade em r crescente.

## 2. Partição física dos fatores, não apenas dos maiores

Escreva t=p_1...p_r em ordem crescente e d=p_1p_2. A identidade de diferenças finitas da etapa 49, revisada em 84, é

    A(t)=sum_{S subset {3,...,r}} (-1)^|S| tau(log(U/V)),
    tau(x)=max(0,min(2 log p_1,log d-|x|)),

onde U=prod_{i in S} p_i, V=prod_{i notin S,i>=3} p_i. O sinal do argumento não importa. Derivação: fixe os indicadores de todos os fatores exceto os dois menores na soma alternada de partes positivas. Agrupar os quatro estados dá precisamente a função trapezoidal. Em particular A!=0 implica que ao menos um termo tau>0 existe, isto é, U<dV e V<dU. Como dUV=t, isso equivale a

    sqrt(t)/d < U,V < sqrt(t).                              (2)

Não se pressupõe sinal constante de A. Usamos também a cota de cadeias da etapa 49, |A|<=K_r log p_1, K_r=2 binom(r-2,r/2-1). A decomposição em cadeias simétricas saturadas e a cota de dois termos alternados por cadeia foram demonstradas naquela etapa.

Ponha y=n^b. Seja E o produto de TODOS os fatores de t <=y e s=omega(E). Como delta<=b, s>=1. Se s>=r-1, todos os fatores exceto o maior têm produto <=n^((r-1)b)<n; o maior excederia sqrt(t) e A=0 pela anulação das somas afins sobre os demais divisores (etapa 51). Portanto para termos não nulos s<=r-2.

Se s>=2, então d|E, E<=n^((r-2)b) e d<=E. Em particular dE<n, de modo que n/d>E. Pela (2), tanto U quanto V excedem E. Logo AMBOS contêm algum primo >y: se um deles fosse produto apenas de fatores <=y, dividiria E e seria <=E. Defina a=gcd(U,E), c=gcd(V,E); então ac=E/d, U=a u, V=c v, ambos u,v>1, P^-(uv)>y. A liberdade de quadrados garante a remoção exata dos pequenos. Temos t=Euv e

    n/(d a)<u<N/a.                                         (3)

A diferença essencial em relação a 93–94: a largura logarítmica desta banda é log d+log(N/n), envolvendo SOMENTE OS DOIS MENORES primos, e u,v podem ser compostos, não necessariamente primos. Não há necessidade de identificar nem contar separadamente os maiores fatores. Para cada E existem no máximo 2^(s-2) possibilidades de a|E/d. Toda contribuição não nula com s>=2 está coberta por ao menos uma delas. Relaxar a partição de fatores grandes, a liberdade de quadrados e seu número de fatores é lícito numa majorante não negativa. Não se divide por multiplicidade de testemunhas sem prova.

## 3. Lema de crivo para pares de inteiros rugosos em banda ancorada

Para 2<=d<=E<=n^(1/100), d|E, a|E/d, R=n/(da), B=N/a, D=floor(y), e um subintervalo J=(Y1,Y2] da janela, h'=Y2-Y1, provamos uniformemente

    #{u,v>=1: R<u<=B, Euv in J, P^-(uv)>y}
       <<_r h' log d/(E log² n)
                  + n^(3/4+2b) log^5(2n).                  (4)

A convenção P^-(1)=infinito não causa problema; os dois valores são grandes na banda para os parâmetros usados. Ao contrário do crivo de pares de primos da 93, aqui D<=y é necessário: não se pode presumir que um composto rugoso acima de y não tenha divisor primo em (y,n^(1/20)]. Isso custa apenas uma constante dependente de r.

Para l1,l2<=D², a contagem exata de inteiros u,v com l1|u,l2|v é

    C(l1,l2)=sum_{R<u<=B,l1|u}
             (floor(Y2/(E u l2))-floor(Y1/(E u l2))).

A parte sem pisos é h' log(B/R)/(E l1 l2)+O(1), usando a soma harmônica sobre u=l1 j e h'/(E l2 R)<=O(da/E)<=O(1), pois da|E. Temos R>>n^.99, B<=N e l1<=D²<<R.

Em bloco diádico u~P, P>=R/2, P<=N, j~P/l1, considere f(j)=ell Y/(E l1 l2 j), Y=Y1 ou Y2. Sua segunda derivada tem módulo comparável a ell Y l1²/(E l2 P³), com razão de comparabilidade absoluta. Pelo teste de segunda derivada de van der Corput (Graham–Kolesnik, Teorema 2.2),

    |sum e(f(j))|
      << sqrt(ell Y/(E l2 P)) + sqrt(E l2 P³/(ell Y l1²))
      << sqrt(ell n) + n^(.505+b)/sqrt(ell).

Aqui EP>=n/2, E<=n^.01, l2<=n^(2b), P<=n+1 e Y~n². Como r>=4, b<=.0025, o segundo expoente <=.5075. Com corte K=floor(n^1/4), Erdős–Turán dá discrepância O(n^3/4) em cada bloco: o termo de comprimento/K é O(n^3/4), a primeira soma de frequências é O(n^5/8), a segunda O(n^(.505+b)). Integrar os superníveis das partes fracionárias (intervalos) controla a soma centrada de partes fracionárias pela discrepância. O número de blocos é O(log(2n)), e os dois extremos Y têm a mesma estimativa. Logo

    C(l1,l2)= h' log(B/R)/(E l1 l2)
                         + O(n^3/4 log(2n)).

A expansão de 1_{h|uv} para h livre de quadrados em 3^omega(h) termos de divisibilidade separada usa 1_{p|uv}=1_{p|u}+1_{p|v}-1_{p|u,v}. Densidade multiplicativa g(p)=2/p-1/p². Reutilizamos a forma quadrática demonstrada em 93, com pesos de Selberg xi_i livres de quadrados de suporte i<=D, xi_1=1, |xi_i|<=1. O quadrado (sum_{i|uv} xi_i)² é 1 para TODOS os pares P^-(uv)>y, independentemente de u,v serem primos; nos outros pares é não negativo. A diagonal ótima é 1/G_2(D), com

    G_2(D)=sum_{h<=D} mu²(h) prod_{p|h}g(p)/(1-g(p))
           = (1/2)log² D+O(log(2D)).

A normalização segue da convolução com tau(h)/h: fatores locais (1+[g(p)/(1-g(p))]p^-s)(1-p^(-1-s))² têm coeficientes não constantes O(p^-2) e valor 1 em s=0. Os módulos com peso log² h são somáveis. O erro dos pesos é

    O(n^3/4 log(2n) sum_{i,j<=D}3^omega([i,j]))
       = O(n^(3/4+2b) log^5(2n)),

pela desigualdade 3^omega([i,j])<=3^omega(i)3^omega(j) e sum_{i<=D}3^omega(i)<<D log²(2D), esta última por tau_3. Como log(B/R)=log d+O(1/n), resulta (4). Nenhuma estimativa de primos em intervalo curto foi assumida. A integração dos superníveis intervalares de W substitui h' por H no principal (integral w=1), e multiplica o resto por no máximo sup w. As desigualdades valem para cada n, não em média.

## 4. Momento do segundo menor primo: nenhuma perda logarítmica

Se s=1, aplique diretamente o crivo unidimensional da etapa 51 ao cofator P^->y, com nível D=floor(y). Seu principal é O_r(H/log n) sum_{p<=n^delta} log p/p=O_r(H delta), pelo limite de Chebyshev theta(x)<<x e soma parcial. Resto O_r(n^(3b)log(2n)), pois p<=y e D²<=n^(2b).

Para 2<=s<=r-2, aplique (4) para cada E e cada a|E/d e multiplique por K_r log p_1. Descarte (t,Q)=1 somente nessa majorante positiva. O principal normalizado por H é

    <<_r (1/log² n) sum_{p_1<...<p_s<=y,p_1<=n^delta}
                          log p_1 log(p_1p_2)/(p_1...p_s).    (5)

A multiplicidade de escolhas de a é <=2^(r-4). O resto total é O_r(n^(3/4+2b+(r-2)b) log^6(2n)/H)=O_r(n^(-6/25)log^6(2n)). Não há soma sobre grandes âncoras, que obrigava a etapa 94 a um erro mais fraco.

Para k=s-1>=1, defina o momento não negativo

    M_k(y)=(1/log n) sum_{q_1<...<q_k<=y} log q_1/(q_1...q_k).

A estimativa M_k(y)<<_k b é uniforme em n: fixe q_1, retire a ordem dos demais por simetria e use
    sum_{q_1<q<=y}1/q << 1+log(log y/log q_1).
Essa desigualdade segue por soma parcial de theta(x)<<x. Agrupe o primeiro primo em 2^(-j-1)b<log q_1/log n<=2^(-j)b. Sua massa ponderada é O(2^-j b), e a massa dos k-1 restantes é O_k((1+j)^(k-1)); a série converge. Para k=1 a mesma afirmação é a soma ponderada usual. Não há limite trocado com delta móvel.

Agora log(p_1p_2)<=2 log p_2. Retire a restrição p_1<p_2 apenas na soma positiva interna. Assim (5) é <= constante de r vezes

    2 [(1/log n)sum_{p<=n^delta}log p/p] M_(s-1)(y)
      <<_r b delta.

O segundo peso é o MÍNIMO dos fatores restantes, e não sua soma ou o segundo maior. Esse é precisamente o mecanismo que absorve TODAS as potências logarítmicas. Se n^delta<2, a soma é vazia. Juntando s=1 e s>=2 provamos (1).

## 5. Consequência para E_Q e limite científico

Para qualquer coleção FINITA de setores pares 4<=r<=2M, pode-se remover toda a parcela com menor primo <=n^delta a custo O_M(delta H)+O_M(n^(-6/25)log^6(2n) H), para delta<=1/(200M). Isso vale em módulo e, portanto, para a soma assinada. A parcela de semiprimos pequenos também admite O(delta H) por crivo unidimensional, mas não é a parte nova da demonstração. Não se permite enviar M a infinito com n sem controlar as constantes, nem escolher delta depois de uma redução de cauda que dependa de delta e M sem verificar a circularidade. O ganho é a fronteira linear, não uma cota abaixo de 2 para o corpo dos setores. A etapa 94 permanece verdadeira sob suas próprias hipóteses; o presente argumento a supera sem precisar de crivo de três ou quatro primos.

Quadrados próprios: relida a cota pontual da 82, R_(Q_*)/H <=(4+o(1))/(eta log n log log n) para Q_* primorial <=n^eta, eta fixo admissível, e a norma quadrática relativa da 83. Não houve melhoria dessa parcela nesta rodada. Falta controlar o resíduo assinado dos setores com rugosidade polinomial, a soma dos setores crescentes e a desigualdade E_Q/H<2 com margem fixa. Não há prova de Legendre ou RH, verificação independente, novidade científica estabelecida ou certificação Lean.

## 6. Referências e testes executados

Fontes primárias conferidas visualmente nesta rodada: P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), Teorema III, p.374 da reprodução, https://users.renyi.hu/~p_erdos/1948-02.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305 eq.(1.1) (usamos theta(x)<<x por soma parcial, não a equação 1.4 com aparente erro tipográfico), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . Para a segunda derivada, conferido visualmente Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . A palestra original de Selberg sobre crivos, ICM 1950, p.286, foi localizada e consultada no trecho indexado https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 ; não se alega inspeção integral. A forma quadrática específica é a dedução da etapa 93, não atribuída como novo resultado ao original.

Executado efetivamente o corpo run de rough_two_blocks_boundary_test.js em V8 antes da publicação da mesma representação textual. Saída:
{
  "vectors": 5239,
  "weightTerms": 1652560,
  "nonzeroVectors": 4758,
  "balancedSubsets": 83318,
  "physical": 596,
  "physicalTerms": 286256,
  "physicalNonzero": 466,
  "anchorCases": 1336,
  "anchorWitnesses": 36840,
  "compositeBoth": 31668,
  "floorCases": 240,
  "floorTerms": 19357,
  "roughCases": 240,
  "roughPairs": 4344,
  "momentCases": 1080,
  "momentTerms": 324720
}

Os vetores inteiros verificam a soma alternada completa, o trapézio e a existência de uma partição equilibrada. As configurações de primos distintos são verificadas por BigInt (produtos, exp(A) via expoentes inteiros, raiz inteira e partições); o corte pequeno utilizado nesses testes é deliberadamente artificial, e a condição dE<n é conferida exatamente antes de aplicar o lema. Há exemplos em que os dois blocos rugosos são compostos, não apenas dois primos. Testes de pisos com extremos inteiros e inclusão-exclusão para rugosidade foram comparados com contagem direta em escala pequena. O momento dos dois mínimos é testado em massas e pesos inteiros artificiais, sem supor que representem recíprocos de primos. Nenhum teste finito certifica a discrepância assintótica, o crivo, a distribuição de primos ou Lean; não houve execução separada de Node.

Decisão metodológica: usar dois blocos rugosos e a identidade dos menores pesos, em vez de perseguir sucessivamente os maiores fatores. Esse mecanismo dá uma terceira economia logarítmica em seis fatores e remove todas as perdas logarítmicas para cada setor fixo. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
