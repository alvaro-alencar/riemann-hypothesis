# Etapa 27 — Transferência mesoscópica do modelo de Dickman e balanço de escalas

10/12/2026. Continuação da Etapa 26. As estimativas de transferência abaixo pressupõem RH; a cota de cauda da etapa anterior é incondicional. Nenhuma prova de Legendre ou certificação formal de RH. A novidade perante a literatura não foi estabelecida.

## 1. Resultado

Fixe 0<c<=1/4, 0<delta<=1/100, r=1-3delta/2 e v=max(c,delta). Para inteiros N>=2 e 1<=M<=N, ponha X=N², Y=(N+M)², H_B=Y-X, n(l)=floor(sqrt(l)). Seja

    B_J(N,M)=(1/H_B) sum_{X<l<Y, mu(l)^2=1,
              P^-(l)>n(l)^c, omega(l)<=J} b_{R_{n(l)}}(l),

com V móvel e R_n=floor(n^r), V_n=floor(n^delta). O peso aqui é 1, não o kernel periódico em cada janela. Seja B_J^* a soma finita de integrais da seção 3 da Etapa 25, com número total de fatores j_d+j_e+1<=J. Em particular B_J^* converge para B(c,r,delta) da Etapa 25 quando J ultrapassa todos os números de fatores possíveis no modelo.

**Proposição (RH).** Para J>=2 fixo,

    B_J(N,M) = B_J^* + O_{c,delta,J}(1/log N
                               + N^(1-a_J) log² N/M),
    a_J=max(1/J,v/2).

A estimativa é uniforme em M<=N, com constantes dependentes dos parâmetros fixos. Para M=1 o erro cresce, e a fórmula não fornece uma assíntota. Para blocos de M>=N^(1-a_J) log^3 N, o erro tende a zero. Quando J é pequeno, a escolha do maior primo como variável interna pode melhorar a escala que usa apenas v; não há melhora universal quando v/2>=1/J.

## 2. Expansão e corte móvel

Para l=p_1...p_j, p_1<...<p_j, j>=2, livres de quadrados,

    b_R(l)=sum_{i=1}^j log p_i 1_{p_i>V}
                 sum_{D subset {1,...,j} without i}
                        (-1)^|D| 1_{prod_{k in D} p_k>R}.

Essa é simplesmente a expansão de alpha_V na definição. A parcela D vazia é zero para R>=1. Cada termo (i,D) tem sinal fixo e peso positivo. Para cada termo, os cortes móveis são sanduichados entre os cortes congelados em N e 2N: as três condições P^-(l)>n(l)^c, p_i>n(l)^delta, prod_D p_k>n(l)^r ficam mais restritivas com n. Para inteiros, >floor(n^r) equivale a >n^r; analogamente para os demais cortes. Basta calcular a mesma assíntota e erro para os dois cortes congelados. Os dois limites serão iguais, pois os fatores 2^c,2^delta,2^r produzem deslocamentos O(1/log N) na coordenada logarítmica.

## 3. Soma sobre o maior primo e orçamento de RH

Fixe p_1,...,p_{j-1}, h=prod dos fatores fixados, e q=p_j. Todos os cortes que envolvem q, incluindo q>p_{j-1} e o corte do produto em D, são limites inferiores para q. Com X<hq<Y, q pertence a um intervalo dentro de (X/h,Y/h). Podemos impor q>N^(2/j), pois q é o maior fator e hq>X. Assim h<=4N^(2-2/j).

Se i=j, a soma interna de log q é dada por theta(b')-theta(a') para os extremos permitidos, até possíveis inclusões de extremos. Se i<j, aplique soma parcial à medida log q, com peso log p_i/log q. Esse peso é positivo, monotônico e <=1 no intervalo admissível. Sob RH,

    theta(y)=y+O(sqrt(y)log²(2y)).

Referências verificadas para a estimativa: L. Schoenfeld, Sharper Bounds for the Chebyshev Functions theta(x) and psi(x). II (1976), Teorema 10 (6.3); E. S. Lee e P. Nosal, Sharper bounds for the error in the prime number theorem assuming the Riemann Hypothesis, JNT 283 (2026), 241–258, DOI 10.1016/j.jnt.2025.12.003. Não é necessária uma constante explícita de Schoenfeld.

O resultado interno é a integral de Lebesgue da função 1 (se i=j) ou log p_i/log u (se i<j) sobre o intervalo admissível, com erro O(N log² N/sqrt(h)). A mesma cota absorve inclusões de extremos. A função peso tem variação <=1; a soma parcial não perde uma potência adicional de log. Como cada h determina unicamente sua lista de fatores ordenados e distintos, a soma absoluta dos erros é

    << N log² N sum_{h<=4N^(2-2/j)} h^(-1/2)
     << N^(2-1/j) log² N.

Depois de dividir por H_B>=2NM, obtemos O(N^(1-1/j)log² N/M). Esta é a primeira contribuição ao expoente a_J.

Alternativamente, use q=p_i como variável interna, o fator distinguido de log q, e conserve a ordenação dos outros j-1 primos. Além de limites inferiores, pode haver um limite superior pela posição na lista, mas a região continua um intervalo. Agora q>N^v (mesmo com cortes congelados em N), logo h<=4N^(2-v). O mesmo argumento de theta e soma absoluta dá erro O(N^(2-v/2) log² N), normalizado por H_B. Esta segunda opção oferece a_j=max(1/j,v/2). Escolhemos a melhor para cada j<=J; a pior dentre elas é a_J. Nenhuma cancelamento bilinear entre erros foi suposto.

## 4. Limite contínuo uniforme

Detalhamos a opção do maior primo; a outra opção tem o mesmo argumento com o fator distinguido na posição i e peso constante.

Para fatores fixados ponha t_k=log p_k/log N, k<j, e t_j=2-sum_{k<j} t_k. A coordenada real log q/log N, q em (X/h,Y/h), difere de t_j em no máximo log 4/log N. As condições de ordenação, de fatores >n^c, de p_i>V, de produto em D>R, e q>N^(2/j), tornam-se desigualdades lineares nas t_k. Fora das faixas de largura O(1/log N) em torno dos hiperplanos de igualdade, a região permitida é todo o intervalo (X/h,Y/h) ou é vazia, uniformemente em M. O mesmo vale para os dois congelamentos N e 2N. Todos os hiperplanos têm um coeficiente não nulo em pelo menos uma das variáveis livres: se q pertence a D, por exemplo, o fator distinguido não pertence a D, e a desigualdade tem pelo menos essa variável livre. O caso D vazio foi removido. No caso da opção q=p_i, D nunca contém q e o corte de D é não constante.

Quando o intervalo inteiro é admissível, a integral do peso é H_B/h vezes 1 ou t_i/t_j, com erro O_j(H_B/(h log N)); no último caso, t_j>=2/j fora das faixas de fronteira. Dentro das faixas, os pesos são limitados por 1 e o erro no modelo normalizado é O(1/h). Para a opção q=p_i, o denominador não aparece e a condição q>N^v garante a faixa relevante. Assim, após normalizar por H_B, o problema é uma soma de produtos de medidas de reciprocais de primos com pesos limitados e regiões poliédricas.

Para qualquer intervalo I contido em [c,3], a medida nu_N(I)=sum_{log p/log N em I}1/p difere de integral_I dt/t por O_c(1/log N), pelo segundo teorema de Mertens com resto O(1/log x). Inclusões de extremos custam O(N^-c). As medidas têm massas limitadas em função de c. Uma faixa de largura O(1/log N) em torno de qualquer hiperplano não constante tem massa O_{c,j}(1/log N) para o produto dessas medidas: fixe todas as coordenadas menos uma cujo coeficiente não é zero e use o limite para intervalos nessa coordenada. O mesmo vale para o produto contínuo. Repetições de primos são excluídas pela ordenação estrita; se ocorrerem em fronteiras de igualdade, já são cobertas pela estimativa de faixa.

Para substituir as medidas discretas pelas contínuas na região poliédrica, substitua uma coordenada por vez. Com as demais fixadas, a seção do poliedro é um intervalo, e o peso 1 ou t_i/(2-sum t_k) tem variação limitada (na região o denominador é >=2/j e o peso <=1). Soma parcial e o limite uniforme de discrepância dos intervalos dão erro O_{c,j}(1/log N) por substituição. A soma finita de erros e fronteiras continua dessa ordem.

Logo cada parcela possui limite independente de M, com o erro da seção 3 mais O(1/log N), e os dois cortes congelados têm o mesmo limite. A soma de sinais e o sanduíche termo a termo justificam os cortes móveis. Para M=N, a seção 3 da Etapa 25 identifica o limite exatamente como B_J^*, restringindo sua expansão ao número total de fatores <=J; portanto o limite aqui é aquele mesmo, sem necessidade de uma hipótese de independência dos fatores. Isso prova a proposição.

## 5. Combinação com a cauda uniforme

Fixe eta>0, escolha K conforme a Etapa 26 e J=3K-1. Escreva B_full(N,M) para o mesmo resíduo sem o corte J. Como a Etapa 26 vale com W=1 em cada janela,

    |B_full(N,M)-B_J(N,M)| <= eta+o(1)

uniformemente em M<=N, pois o limsup pontual sobre n implica a cota em todos n>=N grande e as larguras das janelas somam H_B. Para M=N, a Etapa 25 e a proposição fornecem ainda |B(c,r,delta)-B_J^*|<=eta. Consequentemente

    |B_full(N,M)-B(c,r,delta)|
        <= 2 eta+O_{c,delta,J}(1/log N
                     + N^(1-a_J)log² N/M)+o(1).

Assim, para tolerância fixada, basta controlar um número de fatores de ordem log(1/c)+log(2+1/eta) em vez de 1/c, inclusive antes de considerar médias. A vantagem efetiva no expoente de localização só ocorre quando 1/J>v/2. Não afirmamos uma assíntota exata do kernel W variável dentro das janelas a partir deste resultado. Também não escolhemos c ou eta dependentes de N.

## 6. Confronto com a energia espectral (Etapa 05): o que já se pode dizer para o peso real

Para não confundir uma assíntota de composição em blocos longos com a melhor informação disponível sobre existência de primos, registre uma consequência separada de RH e da redução da Etapa 17. O lema de média quadrática da Etapa 05 admite a seguinte extensão direta a todo kernel W_n(x)=w((x-n²)/(2n+1)) da Etapa 15, com w de classe C² e w,w' nulos nas fronteiras.

Sob RH, pela fórmula explícita suavizada, S(n)-H_n é, salvo contribuição trivial O_w(n^-5), menos a soma sobre zeros de integrais

    Z_n= sum_gamma integral_{J_n} g_n(t) exp(i gamma t) dt,
    J_n=[2log n,2log(n+1)],
    g_n(t)=exp(t/2) W_n(exp(t)).

As integrais convergem absolutamente após duas integrações por partes. Para N<=n<2N, ||g_n||_2²<<_w N e ||g_n''||_2²<<_w N^5, porque o intervalo tem comprimento O(1/N), g_n=O(N) e g_n''=O_w(N³). Os J_n têm interiores disjuntos, e a união tem comprimento 2log 2. A média quadrática de somas de zeros de altura <=2T em intervalo de comprimento limitado (Lema A da Etapa 05) é <=C log(2T) vezes a soma dos quadrados dos coeficientes; vale para ambos os sinais pela mesma prova de contagem unitária de zeros. Para |gamma|<=N, Cauchy–Schwarz dentro de cada J_n e soma dos intervalos dá ||Z^low||_l²<<_w N log N. Para bloco T<|gamma|<=2T, T=2^j N, integre duas vezes por partes e aplique o mesmo argumento a g_n'' e à soma com coeficientes -1/gamma². Isso fornece

    ||Z^T||_l²² <<_w N^5 T^-3 log²(2T).

A soma diádica das normas converge e é O_w(N log N). Assim, sob RH,

    sum_{N<=n<2N}|S(n)/H_n-1|² <<_w log²(2N).

Este é um resultado do tipo Selberg, não uma reivindicação de melhora sobre a literatura. Com a aproximação uniforme da Etapa 17 e a remoção da Etapa 18, para a escolha de c suficientemente pequeno em função da tolerância e>0, o resíduo realmente ponderado B_sf(n,c) satisfaz B_sf/H_n = S/H_n-1 + O(e)+o(1), em que o erro relativo tem módulo <=e+o(1). Para qualquer subconjunto I de M janelas no bloco, por Cauchy–Schwarz,

    (1/M) sum_{n em I} |B_sf(n,c)|/H_n
        <= e + O_w(log(2N)/sqrt(M))+o(1).

Esse último fato já dá controle médio para conjuntos com M/log² N tendendo a infinito, embora só para a escolha especial de c, com tolerância, e sem assíntota exata de cada classe de fatores. Também dá controle para quase todas as janelas, não para cada uma. O resultado das seções 1–5 é diferente: fornece o limite de Dickman/Buchstab para cada corte fixo e classes truncadas, porém em blocos de comprimento muito maior, sem kernel W. Não se deve apresentar o resultado mesoscópico como melhora geral na existência de primos.

## 7. Status e decisão

Os sete testes reais da Etapa 26 incluem a expansão pelo maior primo e o sanduíche de cortes móveis, em aritmética inteira. O cálculo dos expoentes foi testado em frações exatas. Não testam a fórmula explícita infinita, as cotas RH ou o teorema de transferência em escala assintótica. A prova acima está somente em texto. Hash Git do código executado: 815036ca18449f77fa6ed23f8f55926e1fce9e09.

Obstáculo: para uma única janela M=1, mesmo a escolha do maior primo não diminui o erro de theta a ponto de permitir somar os fatores. É necessário cancelamento entre erros internos associados a h distintos, ou outro mecanismo pontual. Nem a eliminação da cauda de muitos fatores, nem o limite macroscópico, nem os controles médios de RH excluem todas as exceções. O próximo passo cientificamente justificável deve concentrar-se nas poucas configurações restantes, especialmente semiprimos intermediários, e em uma estimativa bilinear com ganho real frente à soma absoluta. Não presumir que o crivo de Harman forneça isso na escala sqrt(x).

Nenhuma alteração da main ou da prova formal upstream, nenhum PR ou merge, nenhum build remoto iniciado. Formalização Lean e revisão independente pendentes. Não é uma prova de Legendre ou de RH.
