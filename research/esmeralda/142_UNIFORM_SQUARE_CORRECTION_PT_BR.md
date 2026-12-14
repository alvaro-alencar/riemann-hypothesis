# Etapa 142 — Redução absoluta uniforme da correção quadrática por quatro fronteiras

14/12/2026. HEAD inicial 93e276aa15245e2c986d68f6af7e9fda27108ee1, etapa 141; main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 119, 122, 132–133, 140–141, 82, 116. Mudança: em vez de restringir a cardinalidade ou refinar novamente o setor quártico, usar a anulação afim do núcleo de duas âncoras para controlar a correção EXATA somada sobre todos os setores superiores. Não é uma cota da massa integral dos repetidos.

## 1. Enunciado

Notação da 133: n>=3, L=log n, H=2n+1, janela aberta, W=30v²(1-v)² com v=(t-n²)/H; t=a²b, b livre de quadrados, omega(b) par >=4, m(a,b)=prod_{p^h||a,p|b}(h+1), D(a)=tau(a²). A(t)=sum_{d|t,d<sqrt(t)} lambda(d) log(t/d²). Q_z é primorial até z>=2. Defina

    F_ge4(Q_z;n)= H^-1 sum_{t, (t,Q_z)=1, omega(b)>=4 par} W(t) |A(t)-m(a,b)A(b)|.

Demonstração sem RH (usando a estimativa de contagem 122, seções 4–5, relida):

    F_ge4(Q_z;n) << 1/(z log z) + log(2+L)/(L z) + n^(-1/2000).       (1)

Em particular z~D0 log n, D0>0 fixo, dá O_D0(1/(log n loglog n)), uniformemente em todos os setores superiores simultaneamente e em máscaras adicionais. Juntando a cota F_2 da 133, obtém-se a mesma ordem para todos os núcleos pares não quadrados, pois log²(2+L)/(Lz) é o(1/(z log z)) nesse regime.

Comparação honesta: 133 controla F_j apenas para cada j fixo, sem constante somável; 122 controla a MASSA ABSOLUTA dos repetidos superiores em bloco a O(1/log n). (1) controla a CORREÇÃO absoluta da redução, não a massa original. Não se deduz uma melhoria de 122 sem estimar também m(a,b)A(b).

## 2. Identidade e suporte de quatro fronteiras

Para b=p q U V, p<q os dois menores primos, U|b/(pq), V=b/(pqU). Ponha alpha=log p, beta=log q, x=log(U/V), tau(x)=max(0,min(2alpha,alpha+beta-|x|)). O agrupamento de quatro divisores U,pU,qU,pqU na meia soma de módulos dá lambda(U) tau(x). O polinômio residual da 133 tem coeficientes c_s=c_-s, suporte |s|<=K=2log a, soma c_s=m e soma |c_s|<=D(a). Esta última vale também se diferentes monômios coincidirem, pela desigualdade triangular. Para p^h||a, localmente os deslocamentos são (2h-4k)log p, k=0..h, todos com coeficiente 1 se p|b; caso contrário são (2h-2k)log p, k=0..2h, com coeficiente (-1)^k. O mesmo agrupamento após a convolução dá

    A(a²b)-m A(b) = sum_{U|b/(pq)} lambda(U) J(x),
    J(x)=sum_s c_s [tau(x+s)-tau(x)].                          (2)

A escolha do sinal de s é irrelevante pela simetria. Como tau é 1-Lipschitz, |J|<=D(a)K. Mais importante, se [x-K,x+K] não contém no interior um dos quatro pontos k=±(alpha+beta), ±(beta-alpha), tau é afim nesse intervalo. Então J=0, pois sum c_s s=0. Assim a correção só ocorre em quatro bandas |x-k|<K; a igualdade na fronteira externa não causa termo. Isto é mais localizado do que majorar tau em todo seu suporte, e não usa sinal de lambda(U). É válido para sobreposição entre a e b, sem restrição sobre o número de fatores de b.

## 3. Âncoras pequenas: crivo em bandas estreitas

Tome Y=n^.001, a<=n^.001, p<q<=Y. D0=a²pq (nesta seção D0 é a dilatação). Para cada k, a condição |log(U/V)-k|<K, n²<D0 UV<(n+1)² implica

    n exp((k-K)/2)/sqrt(D0) < U < (n+1) exp((k+K)/2)/sqrt(D0).

O logaritmo da razão dos extremos é K+log((n+1)/n), O(log a) para a>=2. Como |k|<=log(pq), os extremos satisfazem U_min>=n/(a²pq), U_max<=n+1. A janela dilatada coincide com a da 122(4) com g=u=v=1 nas variáveis auxiliares daquele lema. Relaxe somente liberdade de quadrados, coprimalidades e paridade de U,V na contagem POSITIVA, conservando P^-(UV)>q. Para evitar ambiguidade, a entrada é uma contagem de pares, NÃO uma estimativa assinada: para l1,l2<=q², conte j=U/l1 nos extremos escalados e use a diferença de pisos em V/l2. O termo harmônico é H log(U_max/U_min)/(D0 l1 l2)+O(1), pois D0 U_min>=n. Em blocos diádicos j, j>>n^.994, j<=n+1, a fase h T/(D0 l1 l2 j) tem segunda derivada comparável dentro do bloco e entre c h n^-1.008 e C h n^-.982. Van der Corput II e Erdős–Turán com corte n^1/4 dão O(n^.75 log(2n)) para a diferença de pisos (os termos médios cancelam). É a mesma demonstração da 122(4), com a nova banda.

Aplique o crivo bidimensional da 122 seção 5: densidade local 2/r-1/r², nível q, pesos de Selberg de módulo <=1, G2(q)>>log² q. Inclusão-exclusão por r|UV e expansão do quadrado dão erro O(n^.75 q² n^o(1)). Portanto, para cada banda, a contagem é

    << H log a/(a² p q log² q) + n^.75 q² n^o(1).

Não se necessita integrar W; sup W<=15/8. Multiplique por D(a)K e some quatro bandas. Os restos agregados até a,p,q<=n^.001 são O(n^.755+o(1)) antes da divisão por H, pois D(a)log a=n^o(1). O principal normalizado é

    << [sum_{a>=2,(a,Q_z)=1} D(a) log² a/a²]
       * sum_{z<p<q} 1/(p q log² q).

Pelo TNP/Chebyshev e soma parcial, sum_{q>p} 1/(q log² q)<<1/log² p, e sum_{p>z}1/(p log² p)<<1/log² z. Para a primeira série, diferencie o produto absolutamente convergente prod_{r>z} sum_{h>=0}(2h+1)/r^(2h). O momento de ordem dois é O(sum_{r>z}log² r/r²+(sum_{r>z}log r/r²)^2)=O(log z/z); o momento de ordem um é O(1/z). As constantes são absolutas para z>=2. Logo o principal custa O(1/(z log z)). A economia surge por trocar a massa de toda a região de tau pela massa de uma vizinhança de seus quatro pontos de quebra, mantendo o segundo momento de log a.

## 4. Âncora grande e cauda

Se q>Y, a cardinalidade é limitada por 1+2log(n+1)/log Y, constante absoluta (Y=n^.001). Portanto (2) dá |Delta|<<D(a)log a, com constante grande mas fixa, já que há apenas 2^(omega(b)-2) divisores U. Para omega(b)>=4, p<=sqrt(n+1). Escreva b=pv; v tem todos os primos >Y. Relaxamos novamente na majorante positiva. Shiu q=1, alpha=1/4, aplicado a g(v)=1_{P^-(v)>Y}, g(1)=1, no intervalo x=n²/(a²p), y=H/(a²p), dá O(H/(a²p L)): x>y>x^(1/4), log x comparável a L, e sum_{Y<r<=x}1/r=O(1) pela estimativa recíproca de primos (Y é potência fixa de n). Os parâmetros de crescimento de g são uniformes. Multiplicando por D(a)log a e somando p<=sqrt(n+1) custa O(log(2+L)/(L z)) pelo momento de ordem um acima. Não se soma a constante de 133 em cardinalidade variável.

Para a>n^.001, até n^(2/3) conte H/a²+1 múltiplos; acima fixe b<=O(n^(2/3)), com no máximo um a no intervalo (n/sqrt b,(n+1)/sqrt b). Tanto |A(t)| quanto m|A(b)|<=tau(t)log t=n^o(1), inclusive sobreposição. A cauda normalizada é O(n^(-1/2000)). Isto conclui (1) e é uniforme mesmo se z for móvel. Para incluir omega(b)=2 usamos separadamente 133(3), não o argumento p<=sqrt(n+1).

## 5. Testes executados e fontes

Código uniform_square_correction_test.py, executado duas vezes em Python local, saída idêntica:
{'geometry': 1200, 'overlap': 573, 'local_checks': 81840, 'outside': 29066, 'nonzero_local': 38602, 'positive': 486, 'zero': 114, 'arith': 120, 'arith_overlap': 60, 'arith_local': 2550, 'arith_outside': 344}

O teste de geometria usa pesos inteiros artificiais e 2..10 fatores ímpares, e o teste aritmético usa 2..8 primos distintos no núcleo e Fraction para exp(A), exp(tau), sinais e fronteiras; sem tolerâncias de ponto flutuante. Hash de blob Git do arquivo local executado: 970f2401a9e05bb595c158d2cf24a0cf4e0298a8. Um primeiro protótipo JS falhou na verificação aritmética; não foi preservado o vetor da falha e a causa não foi isolada. Esse protótipo foi descartado, não contado como teste bem-sucedido; a identidade foi rederivada e testada independentemente em Python. A falha inicial continua registrada como limitação de auditoria. Os testes não certificam as estimativas de crivo ou assintóticas.

Fontes primárias relidas: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, enunciado de Shiu e uniformidade, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . O crivo de dimensão dois é a dedução interna 122 seção 5, não o enunciado do artigo de Selberg sobre TNP; não tem revisão independente.

## 6. Decisão e limitações

Separar massa do núcleo livre de quadrados com multiplicidade da correção. A correção tem agora controle uniforme em cardinalidade e pode ser eliminada com erro o(1) no primorial móvel, sem a perda loglog da majorante absoluta anterior para repetidos. A massa mA(b) não está eliminada por esta estimativa. Não há melhora de R_Q nem cota E_Q/H<2, certificação Lean ou revisão independente. Não se reivindica prioridade científica. Legendre e RH permanecem em aberto. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa.
