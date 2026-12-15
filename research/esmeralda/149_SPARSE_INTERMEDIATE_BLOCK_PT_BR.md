# Etapa 149 — Bloco intermediário esparso sem lacuna fixa

15/12/2026. HEAD inicial 45cf35ba9eba002782ec571788f595b43c21c42d (148); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidos 147, 148, 146. A 148 exige ausência de fatores em (Z,n^(.01)]. Aqui permitimos número crescente de intermediários até um novo corte móvel. Não reivindicamos prioridade científica.

## 1. Enunciado

Use H=2n+1, N=n+1, L=log n, ell=log L, W e A como na 148. Fixe K>=1, delta>0, z~delta L, Z=L^K, Q_z=prod_{p<=z}p. Fixe 0<kappa<2, M=floor(kappa ell), a=1/50, Y=n^(a/(2 max(1,M))), D=floor(Y). Para n grande Y>Z (caso Z<=z é vazio). Seja J a soma de W(t)|A(t)| sobre t squarefree, paridade par, omega(t)>=4, na janela aberta, coprimo a Q_z, pelo menos dois primos <=Z e no máximo M primos em (Z,Y]. Não se exige ausência de intermediários. Então pontualmente

    J/H <<_{K,delta,kappa} ell^4 L^(-I(kappa)),
    I(kappa)=2-kappa+kappa log(kappa/2)>0.

Em particular kappa=1 dá I=1-log 2 e J=o(H), mesmo permitindo floor(loglog n) intermediários. A cota não assume RH. A mudança do corte Y é essencial: não se afirma a mesma conclusão com Y=n^(.01) e quantidade crescente de intermediários. Para a subclasse sem intermediários, a 148 conserva melhor ordem e corte.

## 2. Separação de produto, não de fatores

Escreva d=d0 e, onde d0 contém TODOS os primos <=Z e e TODOS os primos em (Z,Y]. Por construção e<=Y^M<=n^(a/2). Se d0<=n^(a/2), d<=n^a. Se d0>n^(a/2), existe divisor testemunha f|d0 com n^(a/2)/Z<f<=n^(a/2) (multiplicação sucessiva até cruzar o primeiro limite). A contagem de múltiplos de f é <=H/f+1<=2H/f. Rankin com sigma=1/(2K) dá soma de 1/f sobre tais f <=(n^(a/2)/Z)^(-sigma) prod_{p<=Z}(1+p^(-1+sigma))=n^(-a sigma/2+o(1)), pois log do produto O_sigma(Z^sigma)=O(sqrt L). Como W<=15/8 e |A(t)|<=tau(t)log t=n^o(1) para t sf, essa cauda é desprezível. Não usamos um corte de Rankin com Y subexponencial, que não teria a mesma economia.

## 3. Aplicação uniforme da banda e do crivo

No restante d<=n^a, escreva d=pq m com p<q<=Z os dois menores primos. A identidade de 148 vale para qualquer corte contendo os dois primeiros primos, sem restrição à paridade de m:

    A(t)=sum_{c|m} sum_{UV=t/d} lambda(c)lambda(U) tau(log(c² U/(m V))),
    tau(x)=max(0,min(2log p,log(pq)-|x|)).

O sinal segue agrupando os quatro divisores nas âncoras p,q e usando lambda(t)=+1 na complementação. Para 0<=s<2log p a banda externa de U é (n exp(s/2)/(pq c), N exp(-s/2)/c], largura logarítmica log(pq)-s+log(N/n). U,V são Y-rugosos porque d inclui TODOS os fatores até Y. Vale a análise das seções 2–3 da 148, sem depender de d ser polilogaritmicamente liso: só d<=n^a, R_s>=n/d, B_s<=N e D<=n^(.01) entram na discrepância.

Explicitamente em bloco U~P, j=U/l1, l1,l2<=D², a fase kT/(d l1 l2 j), T~n², tem segunda derivada positiva comparável a kT l1²/(d l2 P³). Van der Corput II dá O(sqrt(kn)+n^.52/sqrt(k)); o caso de derivada grande segue trivialmente. Para não depender da forma tipograficamente ambígua do Teorema III de Erdős–Turán, usamos até a versão enfraquecida com fator B multiplicando sum_{k<=B}|S_k|/k, B=floor(n^(1/8)). Ela dá O(n^(7/8)) por bloco: n/B, sqrt(n) B^(3/2) e n^.52 B são todos O(n^(7/8)). Integração da discrepância para partes fracionárias, mais soma harmônica com erro O(1) (d R_s>=n), dá contagem h log(B_s/R_s)/(d l1 l2)+O(n^(7/8)log(2n)), para qualquer subintervalo de comprimento h<=H. A convenção no extremo não altera o resultado; para integrar o peso W, extremos isolados têm medida zero.

Expandindo os dois quadrados de Selberg da 147, cujo principal é 1/G(D)^2 e cujos coeficientes têm módulo <=1, segue para cada d,c, após integrar os superníveis de W e s,

    H*2(log p log q+log p log(N/n))/(d G(D)^2)
      + O(D^4 n^(7/8) log²(2n)).

G(D)=sum_{r<=D}mu²(r)/phi(r)=log D+O(1), ver derivação da 147. Há <=n^(2a) pares (d,c), pois tau(d)<=d. O resto normalizado é O(n^(-9/200)log²(2n)), usando D<=n^.01. É uma escolha conservadora de discrepância; nenhuma uniformidade nova em primos de intervalos curtos é presumida. Esta etapa reutiliza a construção explícita do crivo da 147 e a geometria da 148, ambas sem auditoria externa.

## 4. Produto de Euler inclinado e ganho

Após somar os c|m e retirar a restrição d<=n^a APENAS do principal positivo, fixe p,q. Os primos adicionais <=Z custam no máximo prod_{z<r<=Z}(1+2/r)=O_{K,delta}(1), como na 148. Os intermediários custam

    T_M=sum_{e sf, P^-(e)>Z, P^+(e)<=Y, omega(e)<=M} 2^omega(e)/e
        <= rho^(-M) prod_{Z<r<=Y}(1+2rho/r),

para qualquer 0<rho<1, pois rho^(omega(e)-M)>=1 nos termos admitidos. Escolha rho=kappa/2. A soma S=sum_{Z<r<=Y}1/r <= ell+O(1) e portanto T_M<< L^(kappa+kappa log(2/kappa)). Para justificar Mertens sem confiar em um erro de impressão de Selberg: o TNP dá theta(x)=O(x), logo psi(x)=O(x) somando potências; log(floor(x)!)=sum_{j<=x}Lambda(j)floor(x/j) implica sum Lambda(j)/j=log x+O(1) por Stirling. As potências p^k, k>=2, contribuem O(1); soma parcial resulta sum_{p<=x}1/p=loglog x+O(1). Também sum_{p<=Z}log p/p=O(log Z)=O(ell).

Como log D~a L/(2 kappa ell), a soma sobre as duas âncoras custa O(ell^4/L²), incluindo o termo log(N/n). Multiplicando T_M obtemos a cota anunciada. I(kappa)>0 em (0,2) pois I(2)=0 e I'(kappa)=log(kappa/2)<0. O parâmetro rho minimiza o expoente 2rho+kappa log(1/rho) em (0,1); em kappa>=2 o método não fornece economia de potência logarítmica. Isso é limitação desta majorante, não contramodelo à conjectura ou à possibilidade de outro método.

## 5. Evidência e fontes

Código sparse_intermediate_block_test.js, commit b72b567ff300597314ed70ed278eeb4c859261a5, blob b9ce3d7824576a50b6a392e15adbad06250cee8f. Corpo run executado duas vezes em V8, saídas idênticas:

    {"limit":200000,"cases":47101,"nonGap":15811,"terms":54416,"tiltChecks":90}

Enumeração exata via BigInt de exp(A) e da identidade para todos os cortes que incluem os dois menores primos dos t sf pares elegíveis. nonGap conta pares (t,corte) com pelo menos um fator adicional antes do corte e cauda não vazia, não simula o regime móvel assintótico. 90 verificações exatas da desigualdade de Euler inclinada com rho=1/2, enumerando subconjuntos de até 12 primos e denominador comum. Código recuperado e comparado integralmente. Testes não certificam a discrepância nem a cota assintótica.

Fontes consultadas: A. Selberg, An Elementary Proof of the Prime-Number Theorem (1949), p.305, eq.(1.1), imagem conferida em https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf ; a eq.(1.4) realmente apresenta denominador x na imagem, por isso foi rederivada aqui. P. Erdős e P. Turán, On a problem in the theory of uniform distribution I (1948), p.374, teorema III, texto recuperado de https://combinatorica.hu/~p_erdos/1948-02.pdf ; screenshot bloqueado, não alegamos inspeção visual. N. Elkies, Exponential sums III, desigualdade II p.1, imagem conferida em https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf . O argumento de inclinação e o corte de Y são deduções desta etapa.

## 6. Decisão e limites

Trocar lacuna fixa por controle crescente da cardinalidade intermediária. A classe com mais de M fatores até Y não foi controlada; o expoente cai a zero quando kappa chega a 2. Não se melhora E_Q global, R_Q nem se obtém E_Q/H<2. Sem revisão independente, certificação Lean, limiar efetivo ou prova de Legendre/RH. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
