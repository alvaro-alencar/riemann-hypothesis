# Etapa 20 — Sinais dos coeficientes de Vaughan: semiprimos, triprimos e quatro fatores

10/12/2026. Continuação do commit a78346a165d5334cd4c606a9fc2500be8c223cf9. Demonstrações elementares de coeficientes, incondicionais. A aplicação à redução das Etapas 17–19 usa RH. Não há demonstração de Legendre, nova certificação Lean ou prioridade científica estabelecida.

## 1. Parâmetros e identidade complementar

Use X=n², H=2n+1, b=(n+1)². Nesta rodada permitimos 0<delta<=1/100 FIXO, epsilon=8delta, eta da Etapa 16 igual a delta (não confundir com a tolerância de crivo), U=floor(n^(1-2delta)), V=floor(n^delta), R=floor(n^(1-3delta/2)). O kernel W é o da Etapa 15 com k>=ceil(4/delta), não negativo, fixo na coordenada normalizada, integral H e nulo nas fronteiras. As provas das Etapas 15–17 aplicam-se com essa escolha: basta usar D=n^(delta/4); os expoentes 1/2+8delta+delta/4 e 2/3+delta/4 são <1. As constantes do erro dependem dos parâmetros fixados antes de n tender ao infinito. Em particular, para cada tolerância e>0 escolhe-se c>0 suficientemente pequeno e fixo, e, pelas Etapas 17–18,

    S(n) = H + B_sf(n,c) + E(n),
    |E(n)| <= e H+o(n),

onde B_sf é a soma de W(l)b_R(l) sobre l em (X,b), livres de quadrados e P^-(l)>n^c. Não se afirma uniformidade em delta,e,c tendendo a zero com n.

Se l é livre de quadrados e composto, a identidade da Etapa 18 é

    b_R(l) = -sum_{p|l,p>V} log p T_R(l/p),
    T_R(u) = sum_{d|u,d<=R} mu(d).

Para l primo, b_R(l)=0. O objetivo desta etapa é determinar sinais sem majorar cada coeficiente pelo número de divisores.

## 2. Dois fatores

Para l=pq, p<q primos, X<l<b, temos q>n>R, portanto

    b_R(pq)=-1_{p>V} log p -1_{p>R} log q.

O coeficiente é não positivo. A primeira parcela é a única se p<=R; a segunda aparece somente se ambos os primos excedem R.

## 3. Três fatores

Para l=pqr com três primos distintos, o multiplicador de log p é

    -T_R(qr)=-1+1_{q<=R}+1_{r<=R}-1_{qr<=R},

e analogamente para os outros dois. Se q,r<=R, essa parcela vale 1 quando qr>R, e zero em caso contrário. Se exatamente um excede R, vale zero. Se ambos excedem R, vale -1. As parcelas só se contam quando o primo cujo log aparece excede V.

Como R³>b para todo n suficientemente grande, não podem existir três primos acima de R. Se zero ou um excede R, b_R(l)>=0. Se dois excedem R, b_R(l)=-1_{p_min>V}log p_min<=0. A classificação é exata e não requer RH.

## 4. Dois fatores dominantes: fórmula para qualquer número de fatores

Suponha l=pq m livre de quadrados, p,q>R, m<=R. Como R³>b e b/R²<R na nossa escala, estas condições sobre m valem automaticamente para X<l<b com dois primos acima de R. Todos os divisores de l maiores que R contêm p ou q, e todos os que contêm pelo menos um deles são maiores que R. Aplicando a definição de b_R e mu multiplicativa,

    b_R(pq m) = sum_{d|m} mu(d) [
        -alpha_V(qm/d)-alpha_V(pm/d)+alpha_V(m/d)]
       = -(log p+log q) 1_{m=1} - Lambda_{>V}(m).

Usamos alpha_V(q u)=log q+alpha_V(u) quando q>R>V e q não divide u, bem como mu*alpha_V=Lambda_{>V}. Se m composto livre de quadrados, o coeficiente é zero. Se m primo, resta somente -1_{m>V}log m. Esta identidade permite controlar conjuntamente TODOS os inteiros livres de quadrados com dois fatores acima de R, usando somente semiprimos e triprimos; a estimativa efetiva é a Etapa 21.

## 5. Quatro fatores: uma classificação adicional

Se l possui quatro fatores distintos, todos <=R, qualquer complemento de um primo possui três fatores e produto >R, pois l>R² e p<=R. Represente por um grafo os pares de primos cujo produto é <=R. Não existem duas arestas disjuntas, pois seus produtos dariam l<=R². Para cada primo p, seja e_p o número de arestas no complemento de p. Então T_R(l/p)=-2+e_p.

Se e_p<=2 para todos, todas as contribuições são não negativas. Se e_p=3 para algum p, as outras três vértices formam um triângulo, e p não tem arestas (uma aresta de p a qualquer outro vértice seria disjunta da aresta oposta). Logo todos os outros complementos têm e_q=1. O único possível termo negativo é -log p. Se p>V, o saldo é

    sum_{q|l,q!=p,q>V} log q - log p
       >= log l-2log R-3log V >0,

porque R²V³<=n²<l. Se p<=V, o termo negativo é omitido. Assim b_R(l)>=0 para todos os compostos livres de quadrados de quatro fatores com P^+(l)<=R.

Se exatamente um primo p excede R, escreva l=p m, com m produto de três primos <=R. Para m<=R o coeficiente é zero pela Etapa 18. Para m>R, defina e como o número de pares dos três fatores de m com produto <=R. O multiplicador de log p é 2-e; para cada fator q de m, o multiplicador de log q é 1-1_{m/q<=R}, que é não negativo. Assim b_R(l)>=0, exceto quando e=3. Nessa exceção b_R(l)=-log p, pois todos os outros multiplicadores se anulam. Em particular R<p<b/R e R<m<b/R, uma configuração bilinear equilibrada, mas com um fator composto de três primos. Ainda não há cota de massa suficientemente pequena para toda essa exceção; a Etapa 19 controla apenas bandas estreitas em função de c, e não se pode presumir que a constante daquela cota seja independente de c.

## 6. Cinco fatores: a positividade geral é falsa

Para l livre de quadrados composto com j fatores distintos, todos >V, suponha que, para cada complemento de um fator, os divisores <=R sejam precisamente os produtos de até d dos fatores (0<=d<=j-2). Pela identidade alternada dos coeficientes binomiais,

    b_R(l)=(-1)^(d+1) binom(j-2,d) log l.

Em particular, cinco fatores de tamanho comparável a n^(2/5) têm todos os produtos de dois fatores <=R e todos os produtos de três fatores >R, nos nossos parâmetros; o coeficiente é -3 log l. Há configurações assim em escalas arbitrariamente grandes: escolha cinco primos distintos em [t,2t] para t grande (PNT), forme l e n=floor sqrt(l). Então n~t^(5/2), l não é quadrado e as desigualdades de corte valem para n grande, desde que c<2/5 (como nas Etapas 17–18). Isso não dá uma estimativa de densidade ou massa desses casos em uma janela dada. Mostra que não podemos descartar todos os coeficientes de cinco ou mais fatores como positivos.

Os testes exatos são registrados na Etapa 22. As Etapas 21–22 quantificam duas regiões negativas. Main não alterada nesta investigação.
