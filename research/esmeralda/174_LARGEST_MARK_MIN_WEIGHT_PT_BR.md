# Etapa 174 — Marcar o maior primo, pesar pelo menor: redução do setor rugoso de seis fatores

16/12/2026 (Brasília). HEAD inicial 5a990830b0ba7d5f875f640c2a8ec3ca0dc6cdc3 (173), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (176 à frente, zero atrás). Lidas 34–35, 171–173; guia privado e critérios de evidência consultados. Incondicional quanto a RH; dependências do crivo explicitadas abaixo, sem revisão independente nem alegação de prioridade.

## 1. Resultado

Nas notações da 35 e 173, H=2n+1, W=30v²(1-v)², c=1/4 e U_Q é a massa W|A| dos t na janela aberta, coprimos a Q, lambda(t)=1, Omega(t)>=6 e P^-(t)>n^c. Então

    limsup_(n->infty) sup_Q U_Q/H <= 410511698889036/10^15 < 0.411.

A 173 forneceu 0.595508680616361 para a mesma região. A redução do certificado superior é superior a 31%, não uma estimativa da redução da massa verdadeira.

## 2. Testemunhas físicas: separar peso e variável analítica

Se t for livre de quadrados com seis primos distintos, há exatamente 10 subconjuntos S de três fatores cujo produto é <=n, por complementaridade. Escreva S={q1<q2<p}, d=q1 q2. Marque unicamente p, o maior primo de S, e use o peso log q1, não log p. Vale

    |A(t)| <= 12 log P^-(t) <= (6/5) sum_(S curto) log(min S).       (1)

Prova autônoma da primeira desigualdade: ponha L=log t, a=log P^-(t), f(s)=(L-2s)_+. A(t) é a soma alternada de f sobre os 64 subconjuntos, pois na janela d<=n equivale a d<sqrt(t). Emparelhar a inclusão do menor primo dá f(s)-f(s+a)=2 integral_0^a 1_{s+v<L/2} dv. Para cada v, o conjunto de subconjuntos dos outros cinco primos com soma s<L/2-v é um ideal inferior do cubo. Se b_j é a fração de seus subconjuntos de cardinal j, então 1>=b_0>=...>=b_5>=0 (cadeia de permutação uniforme). A soma alternada sum_j (-1)^j binom(5,j)b_j é combinação convexa (incluindo zero) das somas parciais sum_{j<=k} (-1)^j binom(5,j), todas de módulo <=6 pela identidade de Pascal. Integre e multiplique por 2. A segunda desigualdade usa os 10 subconjuntos físicos, cada mínimo >=P^-(t). Não se pressupõe sinal de A. O coeficiente 6/5 é para uma única marca por subconjunto, não para as três marcas da 173.

## 3. Transferência analítica sem perder o peso

Reutilize a discrepância e o crivo ponderado das etapas 168,171–173. Entrada primária: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Mathematika 43 (1996), 73–107, DOI 10.1112/S0025579300011608, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (Teorema 9, página conferida visualmente em 16/12). O enunciado tem r inteiro positivo, y<=x^(3/5)/5, y<=y'<=2y, e expoente 1/[4(2^r-1)] sobre x/y^((r+3)/2).

Fixe d=q1 q2 com q1<q2; o intervalo de p agora tem limite inferior max(n^c,q2), superior (n+1)/d e os limites da caixa da 173. O peso log q1 pode substituir log p por soma parcial com multiplicador log q1/log p, não negativo, decrescente e <=1. Para cada subintervalo de p, a discrepância ponderada da 171 vale com os mesmos erros uniformes nos extremos. A soma parcial portanto custa no máximo uma constante absoluta nos erros e transforma o principal em h/(d l) sum_p log q1/p. Não se aplica o teorema exponencial diretamente a primos sem peso e não se perde uma potência de n.

Como na 173, denote u o extremo superior do expoente do primo marcado e v o de d, s=u+v. Agora a restrição p>q2 só reduz os intervalos e mantém u em [c,1/2+o(1)+2rho]. Use g(u)=max_{4<=r<=9} (((r+1)u/2-1)/(2B_r)), B_r=4(2^r-1), sigma=(1-s)/2+g(u)-delta, k=2g(u)-delta, delta fixo menor que metade do mínimo de g, rho suficientemente pequeno. Os erros agregados e1=1-delta, e2=1-(2-1/B_r)delta e e3=1-u/2+2g(u)-2delta<1, bem como 5u+3v+6sigma<6 e 0<sigma<c, são os mesmos da 173: a nova restrição em p é intervalar para cada d e o multiplicador tem variação limitada. Isso mantém o crivo de Selberg válido para o cofator rugoso. O filtro Q pode ser descartado porque o majorante é positivo; uniformidade em Q não depende da assíntota de A_Q (que na 34 exige Q fixo).

Para o principal, some sobre q1<q2, p>q2, q1q2p<=n+1. O crivo dá h/(G(D)d) sum_p log q1/p com G(D)~sigma log n; multiplique por 6/5 da (1). Integre os superníveis intervalares de W como na 173. Mertens dá as três medidas dx/x, dy/y, dz/z e o peso min(x,y,z), com z=max(x,y,z) na região ordenada. Tome n->infty, rho->0 e delta->0, nessa ordem. Fronteiras de igualdade têm medida zero, g é contínua e positiva, denominadores limitados abaixo. Por simetria das seis permutações,

    limsup sup_Q M_3/H <= (1/5) integral_{x,y,z>=c, x+y+z<=1}
         min(x,y,z) dx dy dz / [xyz ((1-x-y-z)/2+g(max(x,y,z)))].    (2)

Não há fator adicional 3 ou 2: o coeficiente 6/5 na região x<y<z transforma-se em 1/5 no simplex completo. Se a,b,C são as coordenadas ordenadas a<=b<=C, o novo integrando, sem 1/5, é 1/[b C (w/2+g(C))], w=1-x-y-z. Ele é ponto a ponto no máximo a versão da 173 simetrizada: a média das três escolhas de marca é >= a/[xyz(w/2+g(C))], pois cada numerador é >=a e cada denominador de nível é <=w/2+g(C). A desigualdade é estrita no interior fora da diagonal. A melhora não vem de elevar a ordem das somas exponenciais.

## 4. Certificado e extensão

Faça w=1-x-y-z, jacobiano em módulo 1. Use a mesma malha de sobrecobertura da 173: x,y com passo 1/256; em cada canto inferior x0,y0 cubra w até 1-x0-y0-c; primeiro passo 1/65536, seguintes incrementos de ceil(10% do extremo em unidades de 2^-20), truncando no limite. Para a caixa [w0,w1], ponha z0=max(c,1-x0-y0-2/256-w1); b0,C0 são as duas maiores entre x0,y0,z0. As estatísticas de ordem são monótonas em cada coordenada, e g é não decrescente. Logo o denominador da (2) é >= b0 C0(w0/2+g(C0)). Some volumes inteiros das caixas, inclusive a sobrecobertura, com arredondamento para cima de cada parcela a 10^-15. Resultado exato: 410511698889036/10^15.

Na janela aberta é impossível ter oito ou mais fatores físicos >n^1/4, contados com multiplicidade: separe quatro deles dos demais; ambos os produtos inteiros são >n e portanto >=n+1, contradizendo t<(n+1)^2. Isso simplifica o tratamento da fronteira da 173. Para t rugoso não livre de quadrados com p²|t, t/p²>1 (t não é quadrado) e >n^1/4, portanto p<=(n+1)n^-1/8. Contar múltiplos dá O(H n^-1/4+n^7/8) inteiros. Omega<=6 na classe, |A|<=2^6 log((n+1)^2), W limitado; logo essa contribuição é o(H) uniformemente em Q. Assim (2) controla U_Q inteiro, mas não quadrados próprios com fatores pequenos.

## 5. Evidências

Código largest_mark_min_weight_174.js, corpo run executado duas vezes em V8, saídas idênticas:
{"boxes":179206,"upperNumerator":"410511698889036","scale":"1000000000000000","synthetic":1000,"physical":300,"masks":83200}

As 179206 caixas são um certificado racional superior, não amostras de inteiros. Os 1000 vetores inteiros (soma ímpar para evitar empates complementares) e 300 produtos de seis primos distintos verificam (1) e a multiplicidade 10; os 83200 subconjuntos incluem repetições entre experimentos. Para produtos físicos, A é representado por log(num/den) e as comparações são potências de BigInt exatas, sem logs flutuantes. Testes não provam GR, Mertens, discrepância, crivo assintótico nem Lean. Reutilizam-se as entradas analíticas 168,171–173 sem auditoria integral independente.

Decisão: desacoplar o peso combinatório da variável analítica; investigar a mesma ideia para setores de quatro fatores e para fatores pequenos, com sinal quando disponível. Limites: c=1/4 fixo, não há cota global E_Q/H<2, nem melhoria global em R_Q, limiar efetivo, revisão independente ou certificação Lean. Legendre e RH permanecem abertas.
