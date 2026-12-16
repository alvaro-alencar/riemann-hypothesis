# Etapa 172 — Nível de crivo adaptado ao produto efetivo das testemunhas

16/12/2026 (Brasília). HEAD inicial ce7ab22e60e7c9ca346d5280c8418df82442d2b3 (171); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Comparação com cab7e815b196141927deb0db14c96c5bd9d8a7af: 174 à frente, zero atrás. Lidas 34–35, 38, 84–85, 169–171 (seções pertinentes). Sem RH, sem alegação de prioridade. A estimativa anterior preservava o simplex no principal, mas no erro tratava toda testemunha como se dp estivesse na fronteira n. Aqui preservamos a folga de produto também no nível do crivo.

## 1. Resultado pontual

Conserve M_m(n,epsilon;Q), H, W, A(t), c=1/m-epsilon da 171 (2m primos distintos todos >n^c, massa absoluta W|A|). Fixe m>=2 e 0<epsilon<=1/[2m(2m+1)], B=4(2^(2m)-1), L=m epsilon, gamma=[(2m+1)c/2-1]/(2B)>0.

    limsup_(n->infty) sup_Q M_m/H
    <= 2/[(2m-1)(m-1)!] *
       integral_{x_i>=c, S=sum x_i<=1}
       dx_1 ... dx_m / [x_1 ... x_(m-1) ((1-S)/2+gamma)]       (1)
    <= 4 L^(m-1) log(1+L/(2gamma)) /
       [(2m-1)((m-1)!)² c^(m-1)].                            (2)

A primeira integral da 171 tinha nível CONSTANTE sigma_old=1/(16mB). Como gamma>=2 sigma_old, o integrando de (1) é no máximo metade do anterior, e estritamente menor no interior. Na borda m=3, epsilon=1/42, c=13/42, gamma=1/6048, L=1/14, (2) é <0.059. O majorante explícito simples da 171 para essa mesma borda é >1.53 e <1.54. São comparações de certificados superiores, não de massas observadas. O ganho de (1) decorre da folga no erro, não de uma hipótese de distribuição de primos.

## 2. Crivo por caixas de expoentes

Use as testemunhas físicas da 171, t=d p v', d produto não ordenado de m-1 primos distintos, p marcado, dp<=n+1, todos os fatores >n^c. A multiplicidade e o majorante da 84 dão |A(t)|<=2/(2m-1) sum_testemunhas log p. Todos os relaxamentos são em soma não negativa.

Em vez de fixar o limite superior de p apenas pelo valor de d, particione tanto log d/log n como log p/log n em uma malha FINITA de passo rho>0, antes de n->infty. Para uma caixa denote por v,u os extremos superiores respectivos; s=u+v. Ignore caixas que não intersectam o suporte físico; para n grande, s<=1+2rho+o(1), u>=c, v>=(m-1)c, u<=1+rho+o(1). Mantenha a condição exata p<= (n+1)/d dentro da caixa. Para d fixo o intervalo de p continua sendo um intervalo (possivelmente vazio). Em cada caixa escolha

    sigma=(1-s)/2+gamma-delta, k=2gamma-delta,

com 0<delta<gamma/2 fixo e rho suficientemente pequeno para sigma>0. D=floor(n^sigma), K=floor(n^k). A dependência de sigma em s é legítima pois há finitas caixas com parâmetros fixados; não se usa uma estimativa uniforme com ordem crescente.

## 3. Verificação dos erros (não apenas do principal)

Entrada primária: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Mathematika 43 (1996), 73–107, DOI 10.1112/S0025579300011608, Teorema 9, preprint p.5 https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (página conferida visualmente em 16/12). Reutilize a discrepância ponderada da 171 com ordem r=2m, mas agora o limite de p é também o da caixa. Para x=jY/(dl), 1<=j<=K, l<=D², y<=n^u, a condição y<=x^(3/5)/5 segue de 5u+3v+6sigma<6. A potência de y no teorema é positiva; partição diádica e subintervalos parciais são permitidos. A remoção de potências próprias, Erdős–Turán e os extremos reais são tratados como em 168–171.

A soma de erros sobre d e sobre o crivo usa sum_{d<=n^v} d^(-1/B)<< n^(v(1-1/B)) e sum_{i,j<=D} [i,j]^(-1/B)<<D^(2-2/B). As fórmulas da 171, agora com s possivelmente menor que 1, dão os expoentes

    e1=s-k+2sigma=1-delta,
    e2=s+[2-s-(2m+1)u/2+k]/B+(2-2/B)sigma
      =1+[1-(2m+1)u/2]/B+2gamma-(2-1/B)delta
      <=1-(2-1/B)delta,
    e3=s-u/2+2sigma=1-u/2+2gamma-2delta<1.

As igualdades são algébricas; a desigualdade e2 usa u>=c. Em e3, 2gamma<=1/(2mB)<c/2. O domínio GR verifica-se por 5u+3v+6sigma=3+2u+6gamma-6delta<6, pois u<=1+rho+o(1) e gamma<=1/(4mB). Também sigma<=L/2+gamma<c, já que L<=1/[2(2m+1)] e c>=1/m-1/[2m(2m+1)]. Todas as folgas são estritas para m,epsilon,delta,rho fixos; a ligeira sobrecobertura s>1 não invalida as identidades. Em particular o crivo de Selberg da 84 vale 1 nos cofatores físicos rugosos e é não negativo em todos os outros.

O nível adaptativo não poderia ser usado se somássemos o pior limite de p em toda a faixa de d, pois isso substituiria s por 1. A nova subdivisão é indispensável para transferir a folga 1-s ao erro e ao principal.

## 4. Integração e ordem dos limites

Para subintervalo J de comprimento h, o principal da caixa é

    2h/[(2m-1)G(D)] sum_d 1/d sum_{p admissível} log p/p,

com erro o(H) (uniforme em J,Q, para cada malha fixa), G(D)=log D+O(1). Some as caixas e integre os superníveis intervalares de W, cuja integral de comprimentos é H. Não há uma malha crescente com n. Mertens e Mertens ponderado dão as medidas produto dx_i/x_i para os m-1 fatores não marcados e dx_m para o marcado, após dividir sua massa por log n. Como na 171, ordenar os m-1 fatores custa (m-1)! e permitir repetições só aumenta o principal. Todas as fronteiras de caixas e do simplex têm medida zero; dp<=n+1 tende a S<=1. Primeiro n->infty, depois rho->0 para delta fixo, por continuidade e denominador >=gamma-delta no simplex. Por fim delta->0. Isso produz (1); não se alega uma estimativa relativa para epsilon variável com n.

Para (2), escreva y_i=x_i-c, T=sum y_i<=L; substitua os denominadores x_i por c. O volume da seção simplex dá integral_0^L T^(m-1)/[(m-1)!(gamma+(L-T)/2)] dT. Majorize T^(m-1) por L^(m-1) e integre exatamente o recíproco restante, que dá 2 log(1+L/(2gamma)). Para seis fatores na borda, o argumento do log é 217. O polinômio de Taylor de exp(11/2) até grau 16 é >217 (certificado racional no código); portanto log(217)<11/2. (2) fica <19404/331240<59/1000. O segundo majorante da 171 é 21337344/13912080, entre 1.53 e 1.54. O certificado novo vale também para a parte positiva desse setor, que é a relevante para um limite superior de E_Q; nenhum cancelamento adicional foi assumido.

## 5. Evidência executada e alcance

Código adaptive_product_sieve_172.js, corpo executado repetidamente em V8 nesta rodada:
{"budgets":166698,"upperFraction":["19404","331240"],"oldUpperFraction":["21337344","13912080"],"taylorTerms":17}

São 166698 configurações racionais (m=2,...,10; 21 epsilon, 21 s, 21 u, dois delta; incluem repetições e epsilon=0 apenas como teste de orçamento). Checam e1,e2,e3, domínio, nível de crivo e comparação gamma>=2 sigma_old com BigInt exato. O teste de Taylor e as frações certificam a comparação numérica sem ponto flutuante. A prova de malha e a pequena sobrecobertura são analíticas; o teste não prova GR, Mertens, o crivo assintótico ou Lean. O código da 171 já testava as multiplicidades físicas; não se reivindica novo teste dessas identidades.

Decisão: reduzir concretamente o orçamento do setor positivo de seis fatores perto da fronteira, usando a folga multiplicativa antes de somar os erros. Limitação: a estimativa permanece para setores fixos e rugosos, e não resolve as classes assimétricas nem os fatores repetidos. Não se deduz E_Q/H<2, nem melhora de R_Q, nem limiar efetivo; revisão independente e Lean pendentes. Legendre e RH permanecem abertas. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
