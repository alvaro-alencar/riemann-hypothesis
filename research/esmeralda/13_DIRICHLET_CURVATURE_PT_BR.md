# Etapa 13 — Transferência aritmética e cancelamento dos pares próximos

10/12/2026. Continuação do commit 32a34e05ae7b072702687bcd094a236ca0789730 (Etapa 12). Demonstrações em texto sob RH quando indicado. Não é prova de Legendre nem de RH. Não houve nova certificação Lean. Nenhuma reivindicação de originalidade científica. Esta etapa identifica a parte aritmética que ainda exige uma estimativa independente.

## 1. Fórmula de Montgomery: manter o polo até separar as alturas

Referência primária conferida: A. Languasco, A. Perelli e A. Zaccagnini, An extended pair-correlation conjecture and primes in short intervals, Trans. Amer. Math. Soc. 369 (2017), 4235–4250, DOI https://doi.org/10.1090/tran/6835 ; preprint https://arxiv.org/pdf/1311.0597 , Lemas 3–4, equações (2.9), (2.11) e expressões R1,...,R5 nas pp. 7–8 do preprint. Usamos tau=1. A relação com F não exige a conjectura de correlação de pares; o artigo assume RH.

Escreva X=exp(t), altura u, a_k=Lambda(k)/sqrt(k), e defina a série de Dirichlet absolutamente convergente

    B_raw(t,u)=sum_{k>=1} a_k exp(-|t-log k|) exp(-iu log k).

A convergência segue de Lambda(k)<=log k e, para k>X, exp(-|t-log k|)=X/k. Para cada t fixo a série absoluta é finita; não é uma soma truncada em k. Ponha

    P(t,u)=integral_R exp(v/2) exp(-|t-v|) exp(-iu v) dv
          = exp((1/2-iu)t) [1/(3/2-iu)+1/(1/2+iu)].
    B(t,u)=B_raw(t,u)-P(t,u).

A expressão para P segue separando v<t e v>t. Sua soma de frações tem numerador 2; logo |P(t,u)|<<sqrt(X)/(1+u²). Este termo representa exatamente o polo da zeta na fórmula de LPZ. O fator comum exp(iut) tem módulo 1.

Sob RH, para X>=2 e |u|>=1, o Lema 4 com sigma=3/2 dá

    2 sum_gamma X^(i gamma)/(1+(u-gamma)^2)
       = -exp(iut) B(t,u) + O(X^(-1) log(2+|u|)).

Os termos de derivada logarítmica em 3/2-iu, gamma e zeros triviais cabem nesse erro. Pelo Lema 3, o lado esquerdo é O(log(2+|u|)), uniformemente em X, usando a contagem de zeros em intervalos unitários. Portanto B tem a mesma cota.

Escreva I_T={u:1<=|u|<=T}. A equação (2.9) e a diferença de quadrados dão

    2pi F_T(t) = integral_{I_T} |B(t,u)|² du
                  + O(log³(2T) + T X^(-1) log²(2T)).

De fato, o erro de (2.9) é O(log³(2T)), e a substituição pelo lado aritmético, por |B|<<log(2T), custa O(T X^(-1) log²(2T)). Esta é uma especialização das estimativas publicadas, não uma nova cota para F.

## 2. Faixa alta: o polo pode ser removido com erro desprezível

Fixe beta>1, p=(beta-1)/4, X=n(n+1), t=log X, T=n log^p n e s=log^(-(beta+1)/2) T, da Etapa 12. Escolha uma constante A>2+(beta+1)/2 e U=n/log^A n. Para n suficientemente grande 1<U<T. Em todos os três pontos t+j s, j=-1,0,1, X_j=exp(t+j s)~X. Todos os erros a seguir são uniformes nesses pontos.

As alturas 1<=|u|<U contribuem O(U log²(2T)), pelo limite de B. Na faixa I_{U,T}={u:U<=|u|<=T},

    |integral (|B_raw|²-|B|²) du|
       << sqrt(X) log(2T)/U + X/U³.

Isto segue de B_raw=B+P, |P|<<sqrt X/u² e |B|<<log(2T). Assim

    2pi F_T(t+j s)=E(t+j s)+o(n s),
    E(z)=integral_{I_{U,T}} |B_raw(z,u)|² du,

pois o orçamento explícito de erro é

    O(log³(2T) + T/X log²(2T) + U log²(2T)
      + sqrt(X) log(2T)/U + X/U³) = o(n s).

A escolha de A garante U log²(2T)=o(n s), e os demais termos são polilogarítmicos ou menores. Em particular, como cosh(2s)=O(1),

    2pi D_s F_T(t)=D_s E(t)+o(n s),
    D_s f(t)=2 cosh(2s) f(t)-f(t-s)-f(t+s).

A redução é condicional a RH, não à conjectura de correlação. Não se pode simplesmente descartar o polo em todas as alturas: a integral do seu quadrado em alturas baixas pode ter ordem X, muito maior que o orçamento. A separação de alturas evita esse problema.

## 3. Identidade de pares e kernel de Green compacto

Defina v_k=log k e

    H_{U,T}(d)=2 integral_U^T cos(ud) du
             = 2(sin(Td)-sin(Ud))/d, d!=0,
    H_{U,T}(0)=2(T-U).

Expandindo o quadrado da série absolutamente convergente e aplicando Fubini em I_{U,T},

    D_s E(t)=sum_{k,l>=1} a_k a_l K_s(t;v_k,v_l) H_{U,T}(v_k-v_l),
    K_s(t;v,w)=D_s [exp(-|t-v|-|t-w|)].

A soma dupla é absolutamente convergente para t,s,T,U fixos, pois cada uma das três energias se expande em uma série absoluta.

Para s>0 seja g_s(z)=sinh(2(s-|z|))/2 se |z|<=s, zero fora. Em distribuições,

    (4-d²/dz²)g_s=2cosh(2s) delta_0-delta_-s-delta_s.

Para v<=w,

    phi(t)=exp(-|t-v|-|t-w|)
          =exp(v-w) exp(-2 dist(t,[v,w])).

Fora de [v,w], phi''=4phi; no interior phi é constante; nos dois extremos, a derivada sofre saltos negativos de tamanho 2 exp(v-w) cada. Se v=w os saltos coincidem. Logo

    K_s(t;v,w)=exp(v-w) [
        4 integral_v^w g_s(y-t) dy
        + 2 g_s(v-t)+2 g_s(w-t)].

A identidade resulta da aplicação do operador à função phi e convolução com g_s, ou por verificação por partes. Por simetria, vale com v,w ordenados. Consequências:

- K_s>=0.
- K_s=0 quando ambos v,w<=t-s, ou ambos v,w>=t+s.
- Se v<=t-s e w>=t+s, K_s=4 sinh²(s) exp(v-w); pares que atravessam toda a janela continuam presentes.
- Para v=w, K_s=2 sinh(2(s-|t-v|)) no suporte |t-v|<=s, zero fora.

A localização anula contribuições que estão completamente de um lado, mas não todos os pares externos. O sinal da soma depende de H, não do kernel K.

## 4. O termo diagonal é o(n s)

Defina D_diag=sum_k a_k² K_s(t;v_k,v_k) H(0). Para s pequeno,

    D_diag << T s sum_{X exp(-s)<=k<=X exp(s)} Lambda(k)^2/k.

Sob RH, psi(y)=y+O(sqrt(y) log²(2y)), e Lambda(k)^2<=log k Lambda(k), portanto

    sum_{k na janela} Lambda(k)^2/k
        << s log X + X^(-1/2) log³ X.

Assim D_diag << T s² log X + T s X^(-1/2) log³ X. Dividindo por n s, o primeiro termo tem ordem log^(p-(beta+1)/2+1) n=log^(-p)n e o segundo tende a zero. Logo D_diag=o(n s). As constantes são implícitas; isso não é uma estimativa numérica efetiva para n pequeno.

Conclui-se, sob RH,

    2pi D_s F_T(t) = sum_{k!=l} a_k a_l K_s(t;v_k,v_l) H_{U,T}(v_k-v_l)
                       + o(n s).

A condição suficiente da Etapa 12 equivale nesta redução a que a soma ASSINADA dos pares distintos seja o(n s). Não se demonstrou essa cota.

## 5. Uma obstrução quantitativa: os pares próximos já têm contribuição positiva >> X s²

Aplique RH e os parâmetros acima. Restrinja os logaritmos v_k ao intervalo central [t-s/2,t+s/2], e particione-o em bins de largura no máximo 1/(2T). Há O(s T) bins, pois sT->infinito. Escreva M_i=sum a_k em cada bin.

A estimativa para psi implica que M=sum_i M_i >> s sqrt X: a janela tem comprimento em k da ordem sX, e o erro O(sqrt X log² X) é o(sX). Portanto por Cauchy–Schwarz,

    sum_i M_i² >> (s² X)/(s T) = sX/T.

A soma das contribuições diagonais de massa a_k² é O(s log X + X^(-1/2) log³ X) pela seção 4. Ela é o(sX/T), uma vez que X/(T log X)->infinito. Assim

    sum_i sum_{k!=l no mesmo bin} a_k a_l >> sX/T.

Para tais pares, |v_k-v_l|<=1/(2T), e H>=2(T-U)cos(1/2)>>T. Pela expressão de Green e as duas parcelas nos extremos,

    K_s(t;v_k,v_l)>=2 sinh(s) exp(-1/(2T)) >> s.

Logo a contribuição dos pares distintos nessa SUBCOLEÇÃO é

    S_near >> X s².

Cada parcela dessa subcoleção é não negativa. A razão X s²/(n s)~n s tende a infinito. Portanto, majorar os termos não diagonais por seus módulos não pode provar a condição da Etapa 12; nem descartar como pequenos todos os pares próximos. A estimativa desejada necessita de cancelamento com os demais pares da própria faixa alta (não com o polo, já removido da faixa alta com erro o(n s)).

Isso não é uma cota inferior para D_s F_T(t) ou para a soma não diagonal completa: as demais parcelas têm sinais variáveis. A cota não refuta RH ou Legendre. Mostra a magnitude quantitativa do cancelamento que precisa ser explicado. Não é lícito aproximar a soma assinada pela subcoleção positiva.

A escala de diferenças em k que corresponde a 1/T na coordenada logarítmica, perto de X, é X/T~n/log^p n. Os pares do mesmo bin são apenas uma parte dos pares nessa escala; pares distantes também aparecem no kernel. O alvo aritmético agora é uma estimativa efetiva de correlação de Lambda(k)Lambda(k+h) com o peso oscilatório H e a localização K. A hipótese usual de Hardy–Littlewood para h fixo, sem uniformidade e erro quantitativo, não basta por si só para essa soma móvel. Não presumimos que uma conjectura de pares de primos seja necessária em toda prova de Legendre.

## 6. Testes realizados e diagnóstico numérico

    python research/esmeralda/dirichlet_curvature_test.py --test
    python research/esmeralda/dirichlet_curvature_test.py

Execução local: 6/6 testes aprovados em 0.019 s. Comparação da fórmula do polo com integração numérica; identidade de Green e positividade; suporte e pares que atravessam a janela; transformada do corte de alturas; expansão de energia para pesos artificiais; limite inferior dos pares de um mesmo bin. Aritmética de ponto flutuante, sem arredondamento certificado.

Relatório adicional com crivo de von Mangoldt, beta=2, p=1/4, s=log^(-3/2)T, U=max(1,n/log^5 n) para evitar U<1 nos exemplos finitos. Em todos esses exemplos U=1; não são verificações do regime assintótico da seção 2. O termo diagonal é calculado na janela completa, e para os pares próximos computa-se somente o limite inferior por bins, antes da divisão por 2pi. Não foi calculada a soma não diagonal completa.

| n | Diagonal/(n s) | Limite inferior dos pares próximos/(n s) | Limite inferior/(X s²) |
|---:|---:|---:|---:|
|32|10.5943386|5.16920411|1.14957764|
|64|9.7181729|8.75616861|1.29245516|
|128|9.33045512|15.213341|1.41738076|
|256|9.22179533|28.6332787|1.62656491|
|512|9.09506611|49.7008647|1.67868803|
|1024|8.86097904|86.0596214|1.69545135|

Os valores ilustram o tamanho das parcelas positivas, não certificam as desigualdades assintóticas nem a cauda. O diagonal é pequeno ASSINTOTICAMENTE em relação ao orçamento, não nos exemplos finitos (a potência logarítmica decai lentamente). Hash Git do código local efetivamente executado: 403295f657f4aae33d1bd247265ec79d6dd3d608.

## 7. Decisão

A transferência de Montgomery para a aritmética é suficientemente precisa; a contribuição de alturas baixas, do polo nas alturas altas e o diagonal não constituem a barreira. A obstrução restante é a correlação assinada de pares distintos, com cancelamento de uma contribuição positiva de ordem pelo menos X s² até uma escala o(n s). Não foi obtida tal cota.

Antes de criar outro critério suficiente, estudar o agrupamento por diferenças inteiras e os limites disponíveis para médias ponderadas de pares de von Mangoldt, especialmente sua uniformidade local e o erro na escala X/T. Procurar uma estimativa concreta do termo assinado; não tratar apenas a hipótese Hardy–Littlewood como solução. Se uma técnica fornece apenas majorantes positivos ou erros superiores ao orçamento, registrar a limitação. A linha geométrica de Alpöge permanece suspensa nos termos da Etapa 10. Não existe ainda mecanismo comprovado extraído dessa demonstração que produza a correlação necessária.

Main e prova upstream preservadas. Nenhum PR, merge, build remoto ou gasto iniciado nesta etapa. A revisão independente em Lean e a originalidade perante a literatura permanecem pendentes. Nenhuma prova nova de RH ou Legendre.
