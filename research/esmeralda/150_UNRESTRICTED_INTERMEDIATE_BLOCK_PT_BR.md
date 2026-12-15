# Etapa 150 — Bloco intermediário irrestrito e constante explícita de duas âncoras

15/12/2026. HEAD inicial 3a2f055652ddced7ecd0b01349c3f994a2b55c4c (149); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 146–149. A 149 perde a economia quando a cardinalidade intermediária atinge 2 loglog n. Aqui retiramos a restrição de cardinalidade integralmente: trocamos o controle da cauda por um segundo momento em janela curta, e conservamos a ordenação das duas menores âncoras no principal. Não reivindicamos prioridade científica.

## 1. Resultado

H=2n+1, N=n+1, L=log n, ell=log L, W(t)=30v²(1-v)², v=(t-n²)/H, A(t)=sum_{h|t,h²<t} lambda(h) log(t/h²). Fixe delta>0, z~delta L, Q_z=prod_{p<=z}p, K>1 e Z=L^K. Seja J_all a soma W(t)|A(t)| na janela aberta, sobre t livre de quadrados, omega(t)>=4 par, (t,Q_z)=1, cujos dois menores fatores p<q satisfazem q<=Z. Não há condição sobre os demais fatores, nem lacuna ou limite de cardinalidade. Então

    limsup_{n->infty} J_all/H <= 2(log K + 1/K - 1).

Mais geralmente, uniformemente para z<=Z<=z^B com B fixo, a majorante é 2(log R+1/R-1)+o(1), R=log Z/log z. Em particular Z=z^(1+o(1)) dá J_all=o(H) sem restrição intermediária. Para K=2 a constante é 0.3862943611..., K=3 dá 0.863891..., K=4 dá 1.272588... . Trata-se da cota de uma subclasse, não de E_Q inteiro. Para K fixo>1 não afirmamos decaimento de J_all/H a zero. A cota não assume RH; reutiliza as estimativas das etapas 147–149, sem auditoria externa.

## 2. Remoção do limite de cardinalidade por segundo momento

Escolha a=1/50, Y=exp(L/ell²), D=floor(Y); para n suficientemente grande, Z<Y<=n^.01. Seja d o produto de TODOS os fatores primos <=Y de t. Se d>n^a, existe divisor f|d com n^a/Y<f<=n^a: multiplique primos até cruzar n^a/Y; o último multiplicador é <=Y. Para cada f, o número de múltiplos na janela é <=H/f+1<=2H/f. Com sigma=1/log Y, Rankin dá, sem usar primalidade dos quocientes,

    # {t sf na janela: d>n^a}/H
      <= 2 (n^a/Y)^(-sigma) prod_{p<=Y}(1+p^(-1+sigma))
      <= exp(-a ell²+O(ell)).

De fato p^sigma<=e, e sum_{p<=Y}1/p=O(ell); (n^a/Y)^(-sigma)=exp(1-a ell²). A contagem não pressupõe filtro primorial. A antiga estimativa pontual tau(t)=n^o(1) não basta para multiplicar esta cauda.

Em vez disso, use Shiu com g(t)=tau(t)^2, multiplicativa não negativa, g(p^j)=(j+1)^2<=4^j, g(t)<<_eps t^eps pela cota elementar de divisores. Na janela x=n², y=H, q=1, alpha=1/3 (e beta=1/3), todas as hipóteses valem. Como g(p)=4, o teorema dá

    sum_{n²<t<=N²} tau(t)^2 << H/log(n²) exp(4 sum_{p<=n²}1/p)
                               << H L^3.

Com W<=15/8, |A(t)|<=tau(t)log t<< L tau(t), Cauchy-Schwarz controla a cauda ponderada normalizada por

    J_tail/H << L^(5/2) exp(-a ell²/2+O(ell))=o(1).

Na verdade é o(L^(-C)) para cada C fixo. Nenhuma dependência do número de fatores de d. Essa troca de método é essencial para o corte subexponencial; não é lícito substituir n^o(1) por uma potência de L em cada t.

## 3. Principal com as âncoras ordenadas

Para d<=n^a, escreva d=pq m com p<q os dois menores fatores; todos os fatores de m excedem q. Cada divisor do restante é cU, c|m, UV=t/d. Como lambda(t)=+1, a identidade de 148–149 é

    A(t)=sum_{c|m} sum_{UV=t/d} lambda(c)lambda(U) tau0(log(c² U/(m V))),
    tau0(x)=max(0,min(2log p,log(pq)-|x|)).

A identidade é assinada; tomamos módulo só após o agrupamento. U,V são Y-rugosos pois d contém todos os primos até Y. A banda R_s=n exp(s/2)/(pq c), B_s=N exp(-s/2)/c satisfaz R_s>=n/d, B_s<=N, e sua largura integrada é 2(log p log q+log p log(N/n)). Assim a estimativa bilateral de 149, seção 3 (com a=.02, D<=n^.01), dá para cada d,c a majorante

    2H(log p log q+log p log(N/n))/(d G(D)^2)
       + O(D^4 n^(7/8) log²(2n)),

G(D)=sum_{r<=D}mu²(r)/phi(r)=log D+O(1) pela 147. A discrepância depende somente de d<=n^a, R_s>=n/d, B_s<=N e D<=n^.01, não de omega(d). O número de pares d,c é <=n^(2a). Erro total dividido por H: O(n^(-9/200)log²(2n)). Somando c|m e relaxando d<=n^a APENAS no principal positivo,

    J_all/H <= 2/G(D)^2 * sum_{z<p<q<=Z}
       (log p log q+log p log(N/n))/(pq)
       * prod_{q<r<=Y, r primo}(1+2/r) + o(1).

É crucial começar o produto em q, não em z. A relaxação pode incluir t que não são de paridade par, mas é feita apenas no majorante não negativo. Não há uso de independência estatística entre as duas partes aritméticas: a fatoração do principal vem dos quadrados de Selberg da 147.

## 4. Avaliação da constante

A estimativa de Mertens sum_{p<=x}log p/p=log x+O(1) é rederivada na 149 por Stirling e psi(x)=O(x). Por soma parcial ela implica sum_{p<=x}1/p=loglog x+C+O(1/log x): o erro integrado converge e a cauda é O(1/log x). Logo, uniformemente Y>=q>z->infinito,

    prod_{q<r<=Y}(1+2/r)=(log Y/log q)^2(1+O(1/log z)),

pois log(1+2/r)=2/r+O(1/r²), com soma dos restos O(1/q). E G(D)~log Y. O termo log(N/n)=O(1/n) é desprezível relativamente ao termo log q. Assim a soma principal é (1+o(1)) vezes

    S(z,Z)=2 sum_{z<q<=Z} [1/(q log q)] sum_{z<p<q} log p/p.

A soma interior é log q-log z+O(1), inclusive no extremo p<q. Ponha u=log q, A0=log z, B0=log Z. A medida dos primos ponderada por log q/q tem cumulativa u+O(1). Para g(u)=(u-A0)/u² em [A0,B0], sup g e variação total são O(1/A0), uniformemente B0/A0 limitado. Integração de Stieltjes por partes, inclusive o O(1) da soma interior, dá

    S(z,Z)=2 integral_{A0}^{B0} (u-A0)/u² du+O(1/A0)
          =2(log(B0/A0)+A0/B0-1)+O(1/log z).

Isso justifica a constante, em vez de usar somente O(1) no produto de Euler. R=log Z/log z->K quando Z=L^K. A constante tende a zero quadraticamente em R-1 (expansão em R=1). O método não fornece cota pequena para todo q: a majorante cresce sem limite com R. A escolha de Y menor que a da 149 é o preço para eliminar cardinalidade na cauda.

## 5. Evidência executada e fontes

Código unrestricted_intermediate_block_test.js, commit 16264c58cfadc33359054af4b95d68c16d00f96e, blob 5e0ca073611eee94296cb2e9cee9b9f121203aed. Executado duas vezes em V8 com saídas idênticas, recuperado e comparado integralmente:
{"limit":300000,"sf":24769,"witnesses":46678,"ordered":46678,"euler":440,"cs":381,"diagnostic":[[10,0.28546298],[30,0.33263669],[100,0.36945886],[300,0.37495265],[500,0.37727259]],"target":0.3862943611198906}

Os testes de testemunhas e ordenação usam inteiros exatamente representáveis; os 440 produtos de Euler e 381 aplicações de Cauchy-Schwarz a pesos divisores inteiros usam BigInt exato. O diagnóstico final calcula S(z,z²) em ponto flutuante, não E_Q e não a assíntota móvel. Não testa o teorema de Shiu nem a discrepância. As identidades de deslocamento são as já testadas em 148–149.

Fontes: P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. Reine Angew. Math. 313 (1980), 161–170, DOI 10.1515/CRLL.1980.313.161, registro em https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/ (não recuperamos a íntegra original nesta rodada). A formulação foi conferida visualmente na p.119 do artigo primário de M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf, e no Teorema A, p.1, de P. Pollack, https://www.pollack-math.net/brunmultiplicative4.pdf. Usamos apenas q=1, parâmetros fixos. Mertens decorre da derivação interna da 149, reforçada pela soma parcial explícita acima.

## 6. Decisão e limites

Retirar o limite de cardinalidade pelo segundo momento, em vez de otimizar o expoente de grande desvio de 149. Para q<=L² a nova constante é <0.387 para o conjunto inteiro dessa classe no limsup, sem exigir lacuna. A fronteira q>L² continua; a cota não se soma automaticamente às cotas de classes sobrepostas. A 149 permanece útil quando se sabe que há poucos intermediários, pois então dá decaimento para K fixo. Não se melhora R_Q, a massa global de E_Q ou se obtém E_Q/H<2. Sem revisão independente, certificação Lean, limiar efetivo ou prova de Legendre/RH. Nenhum merge, force, PR upstream, build remoto solicitado ou despesa externa.
