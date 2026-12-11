# Etapa 49 — Cota pontual ótima do coeficiente e cauda de paridade por cadeias simétricas

11/12/2026. Base fcda272850681892928705a9f4adb23e3132e96d, Etapa 48; Etapas 47, 38, 36, 30 e 26 também consultadas. Mudança deliberada do nível de crivo para os setores de paridade. Resultados abaixo incondicionais, em texto, sem revisão independente ou reivindicação de originalidade. Não se prova Legendre nem RH.

## 1. Cota pontual para cada coeficiente

Conserve X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Para t livre de quadrados com 2m fatores primos distintos, defina A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²). Escreva a_i=log p_i em ordem crescente. Então

    |A(t)| <= 2 binom(2m-2,m-1) log P^-(t).

É uma cota de CADA inteiro, não somente em média. Em contraste com a cota trivial 2^(2m) log t, há uma economia central binomial e o menor logaritmo. O fator é ótimo no modelo de pesos positivos arbitrários: se todos a_i=a, então A=(-1)^(m-1) 2a binom(2m-2,m-1). Para primos distintos em [T,2T], por PNT, os logaritmos divididos por log T tendem a 1; por continuidade o limite normalizado atinge o mesmo fator em módulo. Não se supõe que existam tais produtos em toda janela.

Demonstração: escreva L=sum a_i, S subconjunto dos 2m índices. Por complementação (paridade total par),

    A = (1/2) sum_S (-1)^|S| |L-2 sum_{i in S} a_i|.

Agrupe os quatro estados dos dois menores pesos a=a_1,b=a_2. Para x=sum_{i>=3} a_i - 2 sum_{i in S} a_i, agora S subconjunto dos índices restantes, a contribuição dos quatro estados, sem o sinal (-1)^|S|, é

    (|x+a+b|-|x+a-b|-|x-a+b|+|x-a-b|)/2
      = T_{a,b}(x) := max(0,min(2a,a+b-|x|)).

Logo A é uma soma alternada de uma função trapezoidal não negativa de x. O reticulado booleano dos 2m-2 índices restantes possui uma partição em binom(2m-2,m-1) cadeias simétricas saturadas, cada uma atravessando exatamente uma vez o nível central. Fonte primária: de Bruijn, van Ebbenhorst Tengbergen e Kruyswijk, On the set of divisors of a number (1951), Theorem 2, p.192, https://pure.tue.nl/ws/files/4373475/597494.pdf (páginas 191–192 conferidas visualmente). Alternativamente, a prova elementar por indução duplica cada cadeia C=(S_0,...,S_h) ao acrescentar novo índice j, em (S_0,...,S_h,S_h union {j}) e (S_0 union {j},...,S_{h-1} union {j}), omitindo a segunda quando vazia. A simetria e cobertura se preservam.

Em cada cadeia, x decresce em passos >=2b (pois os pesos restantes são >=b). A região onde T>0 é |x|<a+b, de largura <=4b. Assim há no máximo DOIS valores estritamente positivos em cada cadeia, e, se houver dois, são consecutivos (x é estritamente decrescente e o suporte é intervalo). Seus sinais são opostos; o módulo da soma na cadeia é <=2a. Somar as cadeias prova a cota. Para todos os pesos iguais, só x=0 contribui e a cardinalidade correspondente é m-1, o que prova a igualdade mencionada. A identidade não exige hipótese sobre zeros de zeta. Para m=1 a cadeia restante é a vazia, e a fórmula recupera exatamente A(pq)=2log min(p,q).

## 2. Não há sinal uniforme pelo número de fatores

O sinal de quatro fatores da Etapa 38 continua válido, mas não é lícito estendê-lo a um padrão alternado para todos os números pares de fatores. Em seis pesos (1,1,1,1,1,3), a soma centrada é -4, enquanto em seis pesos iguais a 1 é +12 (verificadas exatamente). O primeiro valor também se realiza assintoticamente, após dividir por log T, escolhendo cinco primos distintos em [T,2T] e um em [T³,2T³], pelo PNT. Como n=floor sqrt(t)~T^4, estes produtos são admissíveis para qualquer c<1/4 fixo, para T grande. Trata-se de um contramodelo de sinal (não de lacuna de primos); não demonstra densidade pontual desses produtos. Assim não se pode descartar toda a classe de seis fatores com um único sinal.

## 3. Cauda de muitos fatores, com c fixo

Para 0<c<=1/4 fixo e inteiro M>=2, ponha L_c=1+log(1/c) e

    T_M(n,c)=sum_{X<t<(n+1)²,mu²(t)=1,P^-(t)>n^c,
                 omega(t)=2m>=2M} W(t)|A(t)|.

Proposição: existe constante absoluta C, independente de c,M, tal que

    limsup_{n->infty} T_M(n,c)/H
        <= C sum_{m>=M} m L_c^(m-1)/(m-1)!.

Esta é uma cota superior pontual por janela (com resto o_{c,M}(H)), não uma média em n e não usa a assíntota da Etapa 48. O menor logaritmo da seção 1 permite adaptar o nível do crivo ao menor fator e retirar o custo 1/c. O fatorial passa a contar aproximadamente METADE dos fatores, em vez de um terço da estratégia da Etapa 26 (ali o objeto era b_R de Vaughan, não A; a comparação refere-se ao mecanismo de contagem, não a uma desigualdade entre os dois resíduos).

Fixe m>=2. Escolha uniformemente k=m-1 fatores de t incluindo o menor p. A média de log d do produto escolhido é

    a_1 + (k-1)/(2m-1) (log t-a_1) <= k/(2m) log t.

Para n suficientemente grande em função de m, log t <= (2+1/(2m)) log n; a média é <=(1-3/(4m))log n. Markov dá pelo menos 1/(4m) dos subconjuntos com d<=Y=n^(1-1/(2m)), pois (1-3/(4m))/(1-1/(2m)) <= 1-1/(4m). São divisores distintos, cada um contém p e tem exatamente k fatores. Assim cada t aparece pelo menos binom(2m-1,m-2)/(4m) vezes. Para cada d escolhido, P^-(d)=p e todos os fatores do cofator v=t/d excedem p, por liberdade de quadrados. A cota da seção 1 e a multiplicidade mostram que a soma da classe é limitada por

    8m binom(2m-2,m-1)/binom(2m-1,m-2)
       * sum_{d<=Y,mu²(d)=1,omega(d)=m-1,P^-(d)>n^c}
             log P^-(d) sum_{v:P^-(v)>P^-(d)} W(dv).

O quociente de binomiais é m(m+1)/[(m-1)(2m-1)] <=2. Não se necessita que todos os v contados tenham o número de fatores original, pois a soma majorante é não negativa.

## 4. Crivo adaptado ao menor fator

Para cada d da soma, p=P^-(d), escolha D=floor(n^(1/(8m))) e y=min(p,D). Conte v sem fatores <=y em um subintervalo J=(Y1,Y2] da janela física, h'=Y2-Y1. A cota clássica de Selberg de dimensão 1 dá

    #v <= C h'/(d log y)+O(y²).

Para explicitar a dependência, use os pesos de Selberg da Etapa 30, agora com densidade g(q)=1/q sobre todos primos q<=y, suporte e<=y e |lambda_e|<=1. A diagonal ótima tem denominador G(y)=sum_{e<=y}mu²(e)/phi(e)>>log y: G(y)>=sum_{e<=y}mu²(e)/e, e a união dos múltiplos de quadrados de inteiros >=2 mostra #{e<=t:mu²(e)=1} >= (2-zeta(2)) t-1; soma parcial fornece a cota. A contagem de cada múltiplo no intervalo de v tem erro <=1, e há <=y² pares de pesos, logo o resto O(y²). As hipóteses são elementares, sem distribuição de primos em intervalos curtos. A fonte primária Selberg, The general sieve-method and its place in prime number theory, ICM 1950, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf , seção de crivo em intervalos de inteiros (texto recuperado, tentativa de screenshot da p.290 retornou erro; a prova específica acima é dada explicitamente e usa a identidade já derivada na Etapa 30).

Como w é não negativo e unimodal, integrar os superníveis (intervalos) fornece

    sum_{v:P^-(v)>p} W(dv) <= C H/(d log y)+O(||w||_infty D²).

Temos log p <= log Y/(m-1) <= log n/(m-1); se y=p, o quociente log p/log y é 1. Caso contrário log D >= log n/(16m) para n grande, logo log p/log y<=16m/(m-1)<=32. Assim o logaritmo do menor primo compensa o denominador do crivo uniformemente em c,m, sem custo 1/c.

A soma dos restos, incluindo log p, custa O_{m,w}(Y D² log n)=O_{m,w}(n^(1-1/(4m))log n)=o(H). A soma dos termos principais é limitada por

    C m H sum_{d acima} 1/d
      <= C m H (sum_{n^c<p<=n}1/p)^(m-1)/(m-1)!
      <= C m H L_c^(m-1)/(m-1)!,

por Mertens, para n suficientemente grande em função de c fixo. Usamos somente n^c<p<=n e positividade das simétricas elementares. O kernel é o mesmo da Etapa 48, com integral 1 e supremo absoluto. Como 2m<=log((n+1)²)/(c log n), há somente um número finito de m para cada c fixo, e a soma dos restos é o_c(H). Estender a série majorante até infinito é lícito por não negatividade. Isso prova a proposição; nenhuma estimativa uniforme em c=c(n) é reivindicada.

## 5. Aplicação à redução da Etapa 48

Por Stirling ou k! >= (k/e)^k, a série da seção 3 tem cauda arbitrariamente pequena para M=O(L_c+log(2+1/epsilon)), com constante absoluta suficientemente grande. Por exemplo, no regime da Etapa 48, c=1/[40(4K+6)], L_c=log K+O(1). Tomar M=3K dá, para K->infty,

    sum_{m>=3K} m L_c^(m-1)/(m-1)!
       = exp(-(3+o(1))K log K).

Esse majorante é assintoticamente menor que a tolerância fatorial da Etapa 48, cujo fator e_K=B^(2K+1)/(2K+1)! tem log e_K=-(2+o(1))K log K. Isto compara MAJORANTES, não erros reais e nem constantes efetivas. Primeiro fixe K,c,M, depois n->infty. O novo corte restringe o resíduo ao número de fatores <6K, contra o teto geométrico ~2/c=320K+480. Alternativamente, para tolerância independente de K, M é da ordem de log(1/c). Não há alegação de atingir uma tolerância prescrita para valores numéricos pequenos de K.

Defina E_{z,<2M}=sum_{mu²(t)=1,P^-(t)>z,omega(t) par,2<=omega(t)<2M} W(t) A(t). Então

    limsup |E_z^sf(n)-E_{z,<2M}(n)|/H
       <= C sum_{m>=M} m L_c^(m-1)/(m-1)!.

Pela Etapa 48, uma cota superior de E_{z,<2M}/H estritamente menor que 2 menos a soma das duas tolerâncias (crivo e cauda) seria suficiente para Legendre assintótica. A parcela com quatro fatores é não positiva; os semiprimos e setores de seis até 2M-2 continuam decisivos. Não se obteve essa cota superior. A redução não presume cancelamento no restante, nem recupera sozinha a paridade perdida. A nova estimativa é uma cota pontual real da cauda, não apenas uma reformulação.

## 6. Testes executados e limites

O corpo da função run de centered_chain_tail_test.js foi executado no ambiente V8, e a representação textual dessa mesma função é a fonte publicada. 5/5 grupos aprovados: 13 reticulados, 8191 vértices conferidos; 1791 vetores ordenados de pesos inteiros em {1,...,5} com 2,4,6,8,10 índices para identidade trapezoidal e limite por cadeia e global; 1776 testes da multiplicidade com limiar (2m-1)log t/(4m) (forma normalizada, para n grande o argumento analítico usa o limiar Y); 25 casos de igualdade; 19 razões binomiais e o contramodelo de seis pesos. Todos os cálculos de teste são inteiros exatos no intervalo seguro de Number (dimensões <=12 para as máscaras e binomiais até n=39, inferiores a 2^53). Não se alega execução separada de Node. Nenhum teste certifica as estimativas assintóticas, a aplicação do PNT ou originalidade.

Main e prova upstream preservadas; sem merge, PR, build remoto solicitado ou despesa externa. Commit com [skip ci]. A publicação e igualdade textual serão conferidas. Ainda faltam revisão independente, formalização Lean, limiar efetivo e controle dos setores baixos. Legendre e RH permanecem em aberto.
