# Etapa 147 — Economia quadrática para duas âncoras pequenas separadas da terceira

14/12/2026 (Brasília). HEAD inicial f6d6193d456058b3edee7da7109b684ed1207ebb (146); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 82, 91–97, 105, 109–110, 119, 121, 123, 132, 145–146 (partes pertinentes). Em vez de refinar a constante de R_Q, voltamos à fronteira squarefree, explorando a distância entre a segunda e a terceira âncora. A 96 crivava na segunda âncora, embora o produto dos dois blocos seja rugoso até a terceira. A 123 tem uma cota linear em norma de classes assinadas; aqui a economia é quadrática em uma subclasse e em norma absoluta por inteiro. Sem RH e sem os lemas assinados 105–108. Não se reivindica prioridade bibliográfica.

## 1. Enunciado

X=n², N=n+1, H=2n+1, W(t)=30v²(1-v)² no suporte v=(t-X)/H, A(t)=sum_{h|t,h²<t} lambda(h) log(t/h²). Fixe b=1/100, 2<=Z<=Y<=n^b, Q qualquer inteiro positivo. Seja J(n,Z,Y;Q) a soma W(t)|A(t)| sobre t squarefree na janela aberta com número par de fatores >=4, os dois menores p<q<=Z, e o terceiro fator >Y, (t,Q)=1. Ponha D=floor(Y), G(D)=sum_{r<=D}mu²(r)/phi(r).

Então, uniformemente em Z,Y,Q, para n suficientemente grande,

    J/H <= 2/G(D)^2 * sum_{p<q<=Z} [log p log q + log p log(N/n)]/(pq)
                     + O(n^(-19/100) log²(2n)).              (1)

Em particular, para Y=n^b e Z=n^c, 0<c<=b fixo,

    limsup_n sup_Q J/H <= (c/b)^2.                           (2)

Para Y=n^b e Z=(log n)^K, K>0 fixo, obtemos O_K((loglog n/log n)^2) pontualmente, inclusive primorial móvel. Se Z<2 a soma é vazia. Também podemos manter quaisquer restrições sobre p,q ou sobre os inteiros na majorante positiva. A fórmula não cobre o caso em que a terceira âncora <=Y, semiprimos ou repetidos. Não é cota global de E_Q.

## 2. Geometria e peso

Pela complementação dos divisores, A(t)=1/2 sum_{h|t}lambda(h)|log(t/h²)| para lambda(t)=+1. Agrupando os quatro estados das duas primeiras âncoras p,q, d=pq, obtemos

    A(t)=sum_{UV=t/d} lambda(U) tau(log(U/V)),
    tau(x)=max(0,min(2log p,log d-|x|)).

Como t é livre de quadrados, cada divisor U dos fatores restantes determina V e um único quarteto. O sinal é lambda(U) (equivalentemente lambda(V) neste setor). A segunda diferença de |x| dividida por 2 dá tau. Portanto |A(t)|<=sum tau. Em todo quarteto P^-(UV)>Y, pois a terceira âncora excede Y. Relaxamos a paridade, a liberdade de quadrados e a coprimalidade de U,V apenas após tomar módulos.

Para 0<=s<2log p, a condição tau(log(U/V))>s equivale a sqrt(t)e^(s/2)/d<U<sqrt(t)e^(-s/2), logo está contida em R_s<U<=B_s, R_s=n e^(s/2)/d e B_s=N e^(-s/2). A largura é log(B_s/R_s)=log d-s+log(N/n)>0. Sua integral em s é exatamente 2log p log q+2log p log(N/n). Aqui a separação da terceira âncora permite crivar AMBOS os blocos até Y, não q, sem perder nenhum termo real. Quando Y=q isto não daria a economia quadrática.

## 3. Discrepância uniforme

Para qualquer subintervalo (A,B] da janela, comprimento h, e l1,l2<=D², conte pares U,V com l1|U,l2|V, R_s<U<=B_s, dUV in (A,B]. A diferença de pisos é

    C(l1,l2)=sum_{R_s<U<=B_s,l1|U}
      [floor(B/(d U l2))-floor(A/(d U l2))].

A soma harmônica dá a parte real h log(B_s/R_s)/(d l1 l2)+O(1), pois h/(d l2 R_s)=O(1). Em bloco U~P, P>=R_s/2, P<=N, a fase para o extremo T=A ou B é k T/(d l1 l2 j), j=U/l1. O teste de segunda derivada de van der Corput dá

    |sum e(f(j))| << sqrt(k T/(d l2 P))+
                          sqrt(d l2 P³/(k T l1²))
                   << sqrt(k n)+n^(1/2+2b)/sqrt(k).

Usamos dP>=n/2, d,l2<=n^(2b), T~n². A derivada segunda mantém sinal e é comparável no bloco, inclusive em subintervalos. Erdős–Turán com K=floor(n^(1/4)) dá discrepância O(n^(3/4)) em cada bloco: comprimento/K, soma de sqrt(k n)/k e soma de n^(.52)/k^(3/2) têm ordens n^.75,n^.625,n^.52. Integrando discrepância de intervalos para as partes fracionárias e somando O(log n) blocos, segue

    C(l1,l2)=h log(B_s/R_s)/(d l1 l2)+O(n^(3/4)log(2n)).

Uniformidade inclusive quando h é muito pequeno. Não há entrada sobre distribuição de primos em intervalos curtos.

## 4. Dois crivos unidimensionais independentes

Em vez de usar o crivo de dimensão 2 da 96, aplique a cada bloco um quadrado de Selberg de nível D: F(u)=(sum_{i|u,i<=D}xi_i)^2. É não negativo, igual a 1 quando P^-(u)>Y. Os pesos são xi_i=i sum_{i|r<=D} mu(r/i) y_r, y_r=mu(r)/(phi(r)G(D)). Pela inversão, xi_1=1; xi_i=0 se i não sf e, se i sf,

    |xi_i|=i/(phi(i)G(D)) sum_{k<=D/i,(k,i)=1}mu²(k)/phi(k)<=1,

incluindo todos os kf, f|i, na soma G. Usando gcd(i,j)=sum_{r|i,j}phi(r), diagonaliza-se

    sum_{i,j<=D}xi_i xi_j/[i,j]=sum_r phi(r)y_r²=1/G(D).

G(D)=log D+O(1): a convolução de mu²(r)/phi(r) com a inversa de 1/r tem fatores locais 1+p^(-s)/(p(p-1))-p^(-2s)/(p(p-1)); a série absoluta de seus coeficientes com peso 1+log r converge e a soma assinada em s=0 é 1. Soma harmônica conclui a estimativa. Estes fatos são rederivados da forma usada na 84, não se requer o crivo graduado da 107.

Majoramos o filtro conjunto por F(U)F(V). Expandir quatro pesos (todos de módulo <=1) usa l1=[i,j], l2=[k,l]<=D² na discrepância acima. O principal fatoriza exatamente em 1/G(D)^2. Portanto a contagem rugosa é no máximo

    h log(B_s/R_s)/(d G(D)^2)+O(D^4 n^(3/4)log(2n)).

A vantagem é a constante principal 1/log² Y, contra 2/log² Y do G2(Y) usado na 96; o preço são D^4 termos em vez de aproximadamente D². Com b=.01 esse preço ainda permite economia de potência. Integre s (comprimento <=2log n) e os superníveis de W, que são intervalos, têm integral dos comprimentos H e altura 15/8. Os extremos físicos têm peso zero e níveis com extremos inteiros podem ser ignorados na integral. Some p<q<=Z (<=Y² escolhas). O resto antes de dividir por H é O(n^(3/4+6b) log²(2n))=O(n^.81 log²(2n)). Isto prova (1).

Para (2), use sum_{p<=Z} log p/p=log Z+O(1); o dobro da soma p<q do produto dos pesos é <=(sum log p/p)^2. O pequeno termo com log(N/n) é desprezível uniformemente, por Mertens ou pelo majorante harmônico trivial. G(floor n^b)=b log n+O(1). A mesma desigualdade fornece a cota polilogarítmica. A constante 1 em (2) é da majorante, não necessariamente ótima para a massa aritmética. Não se alega ganho sobre a totalidade da primeira fronteira; a restrição à terceira âncora é indispensável.

## 5. Fontes, testes e limites

Fontes conferidas: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III, p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf (imagem); N. Elkies, Exponential sums III: the van der Corput inequalities, Math 229, desigualdade II, p.1, https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf (imagem); A. Selberg, An Elementary Proof of the Prime-Number Theorem, Ann. Math. 50 (1949), p.305, eq.(1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (imagem; o denominador é p). A forma quadrática e a adaptação bilateral acima são deduções próprias deste caderno.

Código separated_two_anchor_sieve_test.js: corpo run executado duas vezes em V8, resultados idênticos, com aritmética racional exata via BigInt para exp(A), exp(tau), comparação de razões, bandas e pesos de crivo. Pisos em inteiros pequenos exatamente representáveis, comparados com enumeração independente por produtos/divisores. Seis valores de D, verificação por enumeração de um período completo de resíduos de cada crivo (sua densidade ao quadrado é o produto das densidades independentes). Saída:
{"limit":400000,"cases":34149,"quartets":139968,"bandChecks":559872,"gapCases":17394,"floorChecks":4800,"sieveChecks":6,"residueChecks":30728}
Os 17394 casos são contagem descritiva no corte finito q<=7, terceiro>11, não simulação do regime Y=n^b. Os testes não validam as cotas assintóticas de discrepância ou o teorema dos números primos. Código commit 402664f39b97b9c5d629cfb1aa1e4544339af1ee, blob c5370636cf2ebf39a983abf65fd5d10f5f9a7296, conteúdo recuperado e comparado exatamente.

Decisão: separar a região de duas âncoras pequenas e terceira grande usando nível de crivo independente das duas primeiras. Investigar na sequência a terceira pequena, preservando cancelamento ou testemunhas adicionais; não extrapolar o ganho quadrático àquela região. R_Q não foi melhorado, E_Q/H<2 não foi obtido. Sem revisão independente, certificação Lean, limiar numérico ou prova de Legendre/RH. Nenhum merge, force, PR upstream, build remoto solicitado ou despesa externa.
