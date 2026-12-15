# Etapa 152 — Obstrução para qualquer número fixo de primeiras âncoras

15/12/2026. HEAD inicial 9269239361572eeca418a985705e6e776380ad0a (151), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 149–151. A rodada anterior não publicou a fórmula de quatro âncoras; não a assumimos nem a certificamos aqui. O objetivo é decidir se vale continuar acrescentando um número fixo de primeiras âncoras ao majorante de 150. Resultado: não resolve o crescimento em K, mesmo usando a norma L1 exata. Não reivindicamos novidade bibliográfica.

## 1. Enunciado e escopo

Use as definições de 150: H=2n+1, N=n+1, L=log n, ell=log L, z~delta L, Z=L^K, Y=exp(L/ell²), D=floor Y, a=1/50. Fixe K>1 e um inteiro m>=2. Para cada d, produto de todos os primos de t até Y, conserve as primeiras min(m,omega(d)) âncoras, tome módulo depois desse agrupamento, e use triângulo para os outros fatores; aplique o mesmo crivo bilateral e relaxamento positivo de 150. Denote por B_m(n,K) o principal normalizado desse procedimento (sem os erros de fronteira e discrepância). Então

    liminf_{n->infty} B_m(n,K) >= 4^{-(m-2)} * 2(log K+1/K-1).

A desigualdade é sobre o majorante produzido pelo método, NÃO sobre J_all/H ou E_Q/H. Em particular, para todo m fixo o majorante diverge quando primeiro n->infty e depois K->infty. Mesmo o cancelamento geométrico exato de m primeiras âncoras não basta. Não se trata de limite uniforme para m dependente de n ou K.

## 2. Geometria e sinais

Sejam a1=alpha=log p, a2=beta=log q, aj=log r_j para j>=3. Ponha T(x)=max(0,min(2alpha,alpha+beta-|x|)), F_2=T e F_j(x)=F_{j-1}(x-aj)-F_{j-1}(x+aj). É a expansão assinada de 151, iterada: o sinal negativo é lambda(r_j)=-1. O suporte de F_j está em [-S_j,S_j], S_j=sum_{i<=j} ai. Temos ||T||_1=4alpha beta, e ||F_j||_1<=2||F_{j-1}||_1. Defina rho_j=||F_j||_1/(2^j alpha beta), em [0,1].

Se aj>=S_{j-1}, os dois suportes transladados têm interiores disjuntos; a desigualdade triangular é igualdade. Em particular, se a_j>=2a_{j-1} para todo j>=3, então S_2<=2a2, e S_{j-1}<=2a_{j-1} por indução; portanto rho_m=1. O contato em um extremo não muda L1. Nenhum sinal presumido para A(t).

Para m fixo, os superníveis de |F_j| têm O_m(1) componentes (soma de 2^{j-2} translações de T, cada uma com quatro vértices). Altura O_m(alpha). A banda para cada componente continua R>=n/d, B<=N, como em 151, substituindo pqr pelo produto das âncoras. A largura integrada principal é ||F_j||_1/2, com erro de fronteira O_m(alpha log(N/n)). A discrepância continua O_m(D^4 n^(7/8) log²(2n)) por d,k. O número de pares d,k é <=n^(2a); para m fixo o erro total é o(H). A cota aritmética superior ainda depende do crivo interno de 147–150; a obstrução abaixo para o principal é independente de sua validade.

## 3. Principal e distribuição exata de Euler

Fixe p<q<=Z e P(q)=prod_{q<r<=Y}(1+2/r). Na expansão, cada subconjunto S dos primos adicionais recebe peso w(S)=prod_{r in S}(2/r), depois de somar os divisores k restantes e usar a normalização rho. De fato, para d=pq prod S e j=min(m,2+|S|), a contribuição principal por d é ||F_j||_1 * 2^{|S|-(j-2)}/(2 d G(D)^2) = 2 alpha beta rho_j * w(S)/(pq G(D)^2). Logo após relaxamento d<=n^a,

    B_m(n,K) = 2/G(D)^2 sum_{z<p<q<=Z} alpha beta P(q)/(pq) * E_q[rho_j].

E_q é esperança em uma distribuição FINITA AUXILIAR, não sobre primos na janela: os indicadores de inclusão são independentes com probabilidades 2/(r+2). Para j=m e primeiras m-2 escolhas r3<...<r_m, a probabilidade exata é

    prod_{i=3}^m (2/r_i) * P(r_m)/P(q).

Inclui todos os fatores posteriores sem restrição. O caso de menos escolhas contribui não negativamente. Se não relaxarmos d<=n^a, o principal difere por o(1): somando a cauda dos pesos 2^omega(d)/d, Rankin com sigma=1/log Y dá <=exp(-a ell²+O(ell)), já que p^sigma<=e e sum 1/p=O(ell). O fator 2 alpha beta/G(D)^2 é O(1) uniformemente para q<=Z; rho<=1. Portanto a obstrução não é artefato dessa relaxação.

## 4. Massa da região sem cancelamento

Fixe U>2. Restrinja 2 <= log r_i/log r_{i-1} <= U para cada i>=3, com r2=q. Para q em (z,Z], m,K,U fixos, todos esses r_i<=q^(U^(m-2))<Y para n suficientemente grande. Pela estimativa de Mertens rederivada em 149–150,

    P(r_m)/P(q)=(log q/log r_m)^2(1+O(1/log z)).

Escrevendo u_i=log r_i/log r_{i-1}, o quadrado telescopa em prod u_i^(-2). Uniformemente para cada base v>=z, a soma de 2/r * (log v/log r)^2 sobre v²<=r<=v^U tende a

    integral_2^U 2 du/u³ = 1/4 - 1/U².

Justificativa: sum_{r<=x}1/r=loglog x+C+O(1/log x); soma parcial em u e intervalo compacto [2,U] dá erro O_U(1/log v). Aplicar sucessivamente do último índice para o primeiro, com m fixo, produz probabilidade (1/4-1/U²)^(m-2)+o(1), uniformemente em q. Nessa região rho_m=1 pela seção 2. Logo E_q[rho_j] tem liminf uniforme >= (1/4-1/U²)^(m-2). Deixe U->infty somente DEPOIS de n->infty. O principal de duas âncoras converge a C2(K)=2(log K+1/K-1) pela seção 4 da 150, provando a tese. Para m=2 o produto vazio dá igualdade com C2. Para m=3 recupera-se uma obstrução menos forte que a específica da 151, mas válida para qualquer m fixo. Não se afirma que a constante inferior seja ótima.

## 5. Evidência e decisão

fixed_anchor_obstruction_test.js foi efetivamente executado três vezes em V8, com a mesma saída {"geom":10920,"intervals":6891180,"euler":11263,"subsets":20480}. Os logs inteiros sintéticos testam 2 a 7 âncoras na região de suportes disjuntos, não simulam distribuição de primos. Os vértices são inteiros e as parcelas nunca têm sinais opostos dentro de uma célula aberta (suportes disjuntos); soma de valores absolutos nas extremidades integra exatamente duas vezes a área, usando BigInt. O teste de Euler enumera subconjuntos de até dez primos, compara cada grupo de prefixos com produto exato, inclusive prefixos incompletos, e verifica a massa total. Não testa o limsup aritmético, o crivo ou a conjectura.

Fonte primária conferida visualmente nesta rodada: M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf, para a aplicação de Shiu a tau² usada na cauda de 150. Mertens segue pela derivação elementar de 149–150; o resultado de obstrução não necessita Shiu nem RH.

Decisão: abandonar a sequência de refinamentos por número FIXO de primeiras âncoras como rota para controlar todos os q. Investigar agrupamento coletivo ou adaptativo, ou cancelamento entre as classes que foram separadas por módulos, exigindo controle uniforme de erros. A obstrução não exclui essas alternativas. Nenhuma melhoria de R_Q, cota global de E_Q, certificação Lean ou prova de Legendre/RH. Sem revisão independente. Nenhum force, merge, PR upstream ou build remoto solicitado.
